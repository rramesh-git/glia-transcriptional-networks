"""Pack the DNA sequences of every browser-clickable region into a compact
indexed binary (2-bit bases + N mask), small enough to ride in the image.

Candidate regions per organism:
  - enhancers: H3K27ac peak tracks of the current browser cell types, with the
    same significance floors and cross-condition merge as browser.rs, kept
    when within 250kb of any gene (the browser's search radius)
  - promoters: every gene's TSS +/-2kb (same window browser.rs uses)

Input: data/raw/genome/{hg38,rn6}.fa.gz (Ensembl primary assembly, plain
chromosome names) + derived/regions/{org}_genes.tsv + manifest peak tracks.
Output: derived/seq/{org}_regions.seqbin
  magic "SQB1"
  u32 n_chroms; per chrom: u32 name_len + name (chrN, as used by the browser)
  u32 n_regions
  per region (sorted by chrom idx, start): u32 chrom_idx, u64 start, u64 end
  then blob section, region order: ceil(len/4) 2-bit bytes + ceil(len/8) mask
"""
import gzip
import json
import os
import struct

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

ORG = {
    "rat": {
        "fasta": "data/raw/genome/rn6.fa.gz",
        "genes": "derived/regions/rat_genes.tsv",
        # families = one entry per browser cell type
        "families": [
            ("Schwann cells (sciatic nerve, sham)", [
                ("rat_sc__H3K27ac__sham__peaks", 100.0),
                ("rat_sc__H3K27ac__sham_secondary__peaks", None),  # P15: scoreless, no floor
            ]),
            ("Schwann cells (sciatic nerve, injury)", [
                ("rat_sc__H3K27ac__injury__peaks", 100.0),
            ]),
            ("mature oligodendrocytes (cortex, cultured)", [
                ("rat_ol__H3K27ac__mOL__peaks", None),
            ]),
        ],
    },
    "human": {
        "fasta": "data/raw/genome/hg38.fa.gz",
        "genes": "derived/regions/human_genes.tsv",
        "families": [
            ("Schwann cells (tibial nerve)", [
                ("human_tn__H3K27ac__F53__peaks", 13.0),
                ("human_tn__H3K27ac__M54__peaks", 13.0),
                ("human_tn__H3K27ac__F51__peaks", 13.0),
                ("human_tn__H3K27ac__M37__peaks", 13.0),
            ]),
            ("mature oligodendrocytes (DLPFC)", [
                ("human_ol__H3K27ac__MO_gained__peaks", None),
            ]),
            ("OPCs (DLPFC)", [
                ("human_ol__H3K27ac__OPC_gained__peaks", None),
            ]),
        ],
    },
}

MANIFEST = json.load(open(os.path.join(ROOT, "derived", "manifest_tracks.json"), encoding="utf-8"))


def browser_chrom(name, org):
    if name.startswith("chr"):
        return name
    if name == "MT":
        return "chrM"
    if name in ("X", "Y"):
        return f"chr{name}"
    return f"chr{name}"


def load_genes(path):
    genes = []
    with open(path, encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 6:
                genes.append((p[2], int(p[3]), int(p[4]), p[5]))
    return genes


def load_peaks(track_id, floor):
    rel = next(t["path"] for t in MANIFEST["tracks"] if t["id"] == track_id)
    # the server resolves rat liftover tracks to derived/peaks_rn6 first
    cands = []
    p = rel.replace("\\", "/")
    cands.append(os.path.join(ROOT, "derived/peaks_rn6", os.path.basename(p)))
    cands.append(os.path.join(ROOT, p))
    path = next((c for c in cands if os.path.exists(c)), cands[-1])
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            score = float(p[4]) if len(p) > 4 and p[4] not in (".", "") else 0.0
            if floor is not None and score < floor:
                continue
            out.append((p[0], int(p[1]), int(p[2])))
    return out


def merge(peaks):
    peaks.sort(key=lambda r: (r[0], r[1], r[2]))
    merged = []
    for c, s, e in peaks:
        if merged and merged[-1][0] == c and s < merged[-1][2]:
            if e > merged[-1][2]:
                merged[-1][2] = e
        else:
            merged.append([c, s, e])
    return [tuple(m) for m in merged]


def stitch(peaks, gap=1000):
    """Peaks within `gap` become one enhancer locus (flanking-nucleosome
    doublets), mirroring the server's locus stitching."""
    loci = []
    for c, s, e in peaks:
        if loci and loci[-1][0] == c and s <= loci[-1][2] + gap:
            if e > loci[-1][2]:
                loci[-1][2] = e
        else:
            loci.append([c, s, e])
    return [tuple(m) for m in loci]


def gene_windows(genes):
    wins = sorted([c, max(s - 250_000, 0), e + 250_000] for c, s, e, _ in genes)
    out = []
    for c, s, e in wins:
        if out and out[-1][0] == c and s <= out[-1][2]:
            if e > out[-1][2]:
                out[-1][2] = e
        else:
            out.append([c, s, e])
    return out


def two_bit(seq):
    code = {"A": 0, "C": 1, "G": 2, "T": 3, "a": 0, "c": 1, "g": 2, "t": 3}
    n = len(seq)
    buf = bytearray((n + 3) // 4)
    mask = bytearray((n + 7) // 8)
    for i, ch in enumerate(seq):
        c = code.get(ch)
        if c is None:
            mask[i // 8] |= 1 << (i % 8)
            continue
        buf[i // 4] |= c << ((i % 4) * 2)
    return bytes(buf), bytes(mask)


def build(org):
    cfg = ORG[org]
    genes = load_genes(os.path.join(ROOT, cfg["genes"]))
    print(f"{org}: {len(genes)} genes")

    regions = set()
    for chrom, start, end, strand in genes:
        tss = end if strand == "-" else start
        regions.add((chrom, max(tss - 2000, 0), tss + 2000))

    wins = gene_windows(genes)
    print(f"{org}: {len(wins)} merged gene windows (250kb)")
    # families = one entry per cell type; merging + stitching within a family
    # makes stored spans match the browser's enhancer loci exactly
    for cell_type, tracks in cfg["families"]:
        peaks = []
        for track_id, floor in tracks:
            peaks.extend(load_peaks(track_id, floor))
        merged = stitch(merge(peaks))
        kept = [p for p in merged if any(c == p[0] and s < p[2] and e > p[1] for c, s, e in wins)]
        regions.update(kept)
        print(f"  {cell_type}: {len(merged)} loci, {len(kept)} within gene windows")
    print(f"{org}: {len(regions)} total unique regions")

    by_chrom = {}
    for (c, s, e) in regions:
        by_chrom.setdefault(c, []).append((s, e))

    # chromosome order = FASTA order (so the append order stays sorted and a
    # single binary search over (chrom_idx, start) is valid)
    fasta = os.path.join(ROOT, cfg["fasta"])
    fasta_chroms = []
    with gzip.open(fasta, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                fasta_chroms.append(browser_chrom(line[1:].split()[0], org))
    chroms = [c for c in fasta_chroms if c in by_chrom]
    chrom_idx = {c: i for i, c in enumerate(chroms)}
    index = []
    blobs = []
    n_extracted = 0

    def flush(chrom, seq):
        nonlocal n_extracted
        for s, e in sorted(by_chrom.get(chrom, [])):
            sub = seq[s:e]
            if len(sub) != e - s:
                continue
            packed, maskb = two_bit(sub)
            index.append((chrom_idx[chrom], s, e))
            blobs.append(packed + maskb)
            n_extracted += 1

    fasta = os.path.join(ROOT, cfg["fasta"])
    pending = None
    buf = []
    with gzip.open(fasta, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if pending is not None and buf is not None:
                    flush(pending, "".join(buf))
                cname = browser_chrom(line[1:].split()[0], org)
                pending = cname if cname in by_chrom else None
                buf = []
            elif buf is not None and pending is not None:
                buf.append(line.strip())
        if pending is not None and buf is not None:
            flush(pending, "".join(buf))

    print(f"{org}: extracted {n_extracted} region sequences")
    out_dir = os.path.join(ROOT, "derived", "seq")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"{org}_regions.seqbin")
    with open(out, "wb") as fh:
        fh.write(b"SQB1")
        fh.write(struct.pack("<I", len(chroms)))
        for c in chroms:
            cb = c.encode()
            fh.write(struct.pack("<I", len(cb)) + cb)
        fh.write(struct.pack("<I", len(index)))
        for ci, s, e in index:
            fh.write(struct.pack("<IQQ", ci, s, e))
        for b in blobs:
            fh.write(b)
    print(f"{org}: wrote {out} ({os.path.getsize(out)} bytes)")


if __name__ == "__main__":
    import sys

    orgs = sys.argv[1:] or ["rat", "human"]
    for org in orgs:
        build(org)
