"""Build the motif database for the browser's TF-binding analysis (v2).

JASPAR 2024 CORE vertebrates PFMs -> log-odds matrices + a null grid over
(region length x GC fraction) for the best-window score, so query-time
z-scores are length- and composition-matched instead of assuming a fixed
600bp uniform background.

Output: derived/motifs/motifs.bin (v2)
  magic "MOT2"
  u32 n_motifs
  per motif:
    u32 id_len, id, u32 name_len, name
    u32 width
    grid: LEN_BINS * GC_BINS pairs of (f32 null_mean, f32 null_sd)
    f32 * 4 * width log-odds
"""
import math
import os
import random
import struct

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "data", "raw", "motifs", "JASPAR2024_CORE_vertebrates.txt")
OUT_DIR = os.path.join(ROOT, "derived", "motifs")
OUT = os.path.join(OUT_DIR, "motifs.bin")

PSEUDO = 0.25
BG = 0.25

LEN_BINS = (300, 600, 1200, 2400, 4800)
GC_BINS = (0.35, 0.45, 0.55, 0.65)
SAMPLES = 80
NULL_LEN_CAP = 120

# parse PFMs
motifs = []
with open(SRC, encoding="utf-8") as fh:
    lines = [l.rstrip("\n") for l in fh]
i = 0
while i < len(lines):
    line = lines[i]
    if line.startswith(">"):
        parts = line[1:].split("\t")
        mid = parts[0]
        name = parts[1] if len(parts) > 1 else mid
        rows = {"A": [], "C": [], "G": [], "T": []}
        i += 1
        while i < len(lines) and not lines[i].startswith(">"):
            row = lines[i].strip()
            if row and row[0] in "ACGT" and "[" in row:
                vals = row[row.index("[") + 1:row.index("]")].split()
                rows[row[0]] = [float(v) for v in vals]
            i += 1
        width = len(rows["A"])
        if width and all(len(rows[b]) == width for b in "ACGT"):
            motifs.append((mid, name, np.array([rows[b] for b in "ACGT"], dtype=np.float64)))
    else:
        i += 1
print(f"parsed {len(motifs)} motifs")

converted = []
for mid, name, pfm in motifs:
    col_tot = pfm.sum(axis=0)
    tot = pfm.sum()
    p = (pfm + PSEUDO * tot * BG) / (col_tot + PSEUDO * tot)
    lod = np.log2(p / BG)
    converted.append((mid, name, lod))

rng = random.Random(20261227)


def random_seq(gc, n):
    # per-position: G/C with prob gc, A/T with prob 1-gc
    out = np.empty(n, dtype=np.int8)
    is_gc = np.array(rng.random() < gc for _ in range(n)) if False else None
    # build with numpy for speed
    r = np.random.random(n)
    gc_mask = r < gc
    out[gc_mask] = np.where(np.random.random(gc_mask.sum()) < 0.5, 1, 2)  # C or G
    out[~gc_mask] = np.where(np.random.random((~gc_mask).sum()) < 0.5, 0, 3)  # A or T
    return out


def best_score(lod_t, seq, width):
    n = len(seq)
    if width > n or width > NULL_LEN_CAP:
        return None
    scores = np.zeros(n - width + 1)
    for pos in range(width):
        scores += lod_t[pos][seq[pos:n - width + 1 + pos]]
    return float(scores.max())

grid_shape = (len(LEN_BINS), len(GC_BINS))
null_grids = []
for mid, name, lod in converted:
    width = lod.shape[1]
    grid = np.zeros(grid_shape + (2,), dtype=np.float64)
    if width > NULL_LEN_CAP:
        # crude fallback: constant null scaled by width
        for li in range(grid_shape[0]):
            for gi in range(grid_shape[1]):
                grid[li, gi] = (lod.max() * width * 0.25, 5.0)
    else:
        lod_t = lod.T
        for li, L in enumerate(LEN_BINS):
            for gi, gc in enumerate(GC_BINS):
                best = np.empty(SAMPLES)
                for s in range(SAMPLES):
                    best[s] = best_score(lod_t, random_seq(gc, L), width)
                grid[li, gi, 0] = best.mean()
                grid[li, gi, 1] = best.std() + 1e-6
    null_grids.append(grid)
    if len(null_grids) % 100 == 0:
        print(f"  null grid for {len(null_grids)} motifs", flush=True)

os.makedirs(OUT_DIR, exist_ok=True)
with open(OUT, "wb") as fh:
    fh.write(b"MOT2")
    fh.write(struct.pack("<I", len(converted)))
    for (mid, name, lod), grid in zip(converted, null_grids):
        wb = mid.encode("utf-8")
        nb = name.encode("utf-8")
        fh.write(struct.pack("<I", len(wb)) + wb)
        fh.write(struct.pack("<I", len(nb)) + nb)
        fh.write(struct.pack("<I", lod.shape[1]))
        fh.write(grid.astype("<f4").tobytes(order="C"))
        fh.write(lod.astype("<f4").tobytes(order="C"))
print(f"wrote {OUT} ({os.path.getsize(OUT)} bytes, {len(converted)} motifs)")
