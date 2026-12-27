"""Build binary signal tracks for the genome-browser view.

Parses the native bedGraph/wig signal files, lifts rat rn5 sources to rn6 via
track-cli (values ride in the BED name column), and writes a compact run-length
binary per track:

  derived/signal/{track_id}.sigbin
    magic u32 'SIGB' | version u32 | n_chroms u32
    per chrom: name_len u8 | name | n_runs u32
    then, per chrom in the same order: (start u32, end u32, value f32) * n_runs

Also writes derived/browser_tracks.json, the manifest the API serves.
Human bigWigs are NOT converted: the manifest lists them natively for the
server to read with bigtools.
"""
import glob
import gzip
import io
import json
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SIG_DIR = ROOT / "derived" / "signal"
SIG_DIR.mkdir(parents=True, exist_ok=True)
CLI = ROOT / "rust" / "target" / "release" / "track-cli.exe"
if not CLI.exists():
    CLI = ROOT / "rust" / "target" / "release" / "track-cli"
CHAIN_RN5 = ROOT / "data/raw/ref/rn5ToRn6.over.chain.gz"

SOURCES = [
    # track_id, mark, organism, cell_type, condition, path, source_build, series, lifted_from
    ("rat_sc__H3K27ac__sham__signal", "H3K27ac", "rat", "Schwann cells (sciatic nerve)", "sham",
     "data/raw/rat_sc/GSE63103_Sham_K27Ac.ucsc.bedGraph.gz", "rn5", "GSE63103", "rn5 (Svaren lab)"),
    ("rat_sc__H3K27ac__injury__signal", "H3K27ac", "rat", "Schwann cells (sciatic nerve)", "injury",
     "data/raw/rat_sc/GSE63103_Injury_K27Ac.ucsc.bedGraph.gz", "rn5", "GSE63103", "rn5 (Svaren lab)"),
    ("rat_sc__H3K27ac__sham_secondary__signal", "H3K27ac", "rat", "Schwann cells (sciatic nerve)", "sham (P15 secondary)",
     "data/raw/rat_sc/GSE64971_H3K27ac_P15_sciatic_nerve.ucsc.bedGraph.gz", "rn5", "GSE64971", "rn5 (Svaren lab)"),
    ("rat_sc__H3K27me3__sham__signal", "H3K27me3", "rat", "Schwann cells (sciatic nerve)", "sham",
     "data/raw/rat_sc/GSE84265_Combined_K27Me3.ucsc.bedGraph.gz", "rn5", "GSE84265", "rn5"),
    ("rat_sc__H3K4me3__sham__signal", "H3K4me3", "rat", "Schwann cells (sciatic nerve)", "sham",
     "data/raw/rat_sc/GSE84272_Combined_Sham_H3K4me3_TagDirectory.ucsc.bedGraph.gz", "rn5", "GSE84272", "rn5"),
    ("rat_sc__H3K4me3__injury__signal", "H3K4me3", "rat", "Schwann cells (sciatic nerve)", "injury",
     "data/raw/rat_sc/GSE84272_Combined_Cut_H3K4me3_TagDirectory.ucsc.bedGraph.gz", "rn5", "GSE84272", "rn5"),
    ("rat_ol__H3K27me3__iOL__signal", "H3K27me3", "rat", "OL lineage", "iOL (DMSO)",
     "data/raw/rat_ol/GSM7398489_DMSO_H3K27me3_S6_0-280.wig.gz", "rn5", "GSE232956", "rn5"),
]


def parse_signal(path):
    """Yield (chrom, start, end, value) from a bedGraph or wig (gz or plain)."""
    opener = gzip.open if str(path).endswith(".gz") else io.open
    with opener(path, "rt", errors="replace") as fh:
        chrom, pos, step, span = None, None, None, None
        for line in fh:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            if line.startswith("variableStep"):
                p = dict(kv.split("=") for kv in line.split()[1:])
                chrom, step, span, pos = p.get("chrom"), int(p.get("step", 1)), int(p.get("span", step)), None
                continue
            if line.startswith("fixedStep"):
                p = dict(kv.split("=") for kv in line.split()[1:])
                chrom = p.get("chrom")
                pos = int(p["start"]) - 1
                step = int(p.get("step", 1))
                span = int(p.get("span", step))
                continue
            if step is not None:  # wig data line
                p = line.split()
                if len(p) == 2:
                    start = pos if chrom and pos is not None else None
                    if start is None:
                        continue
                    value = float(p[1])
                else:
                    start, value = int(p[0]) - 1, float(p[1])
                if value == 0.0:
                    pos = (pos if pos is not None else start) + step if line.split()[0].isdigit() is False else pos
                    if pos is None:
                        pos = start + step
                    continue
                yield chrom, start, start + span, value
                if pos is not None:
                    pos += step
                continue
            p = line.split()
            if len(p) >= 4:
                try:
                    yield p[0], int(p[1]), int(p[2]), float(p[3])
                except ValueError:
                    continue


def write_sigbin(path, runs_by_chrom):
    with open(path, "wb") as f:
        f.write(struct.pack("<III", 0x53494742, 1, len(runs_by_chrom)))
        for name, runs in runs_by_chrom.items():
            b = name.encode("utf-8")
            f.write(struct.pack("<B", len(b)))
            f.write(b)
            f.write(struct.pack("<I", len(runs)))
        for name, runs in runs_by_chrom.items():
            for start, end, value in runs:
                f.write(struct.pack("<IIf", start, end, value))


def process(track_id, mark, organism, cell_type, condition, rel_path, build, series, lifted_from):
    src = ROOT / rel_path
    if not src.exists():
        print(f"SKIP {track_id}: missing {rel_path}")
        return None
    print(f"{track_id}: parsing {rel_path} ...")
    intervals = list(parse_signal(src))
    print(f"  {len(intervals)} intervals parsed")
    if build == "rn5":
        with tempfile.TemporaryDirectory() as td:
            pre = Path(td) / "pre.bed"
            post = Path(td) / "post.bed"
            with io.open(pre, "w", newline="\n") as f:
                for chrom, start, end, value in intervals:
                    f.write(f"{chrom}\t{start}\t{end}\t{value!r}\n")
            r = subprocess.run([str(CLI), "liftover", "--input", str(pre), "--chain", str(CHAIN_RN5),
                                "--output", str(post), "--min-match", "0.1"],
                               capture_output=True, text=True)
            print("  " + r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "  (no lift output)")
            lifted = []
            for line in io.open(post):
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                name = p[3]
                if "_p" in name:
                    name = name.rsplit("_p", 1)[0]
                try:
                    lifted.append((p[0], int(p[1]), int(p[2]), float(name)))
                except ValueError:
                    continue
            intervals = lifted
    runs_by_chrom = {}
    for chrom, start, end, value in intervals:
        runs_by_chrom.setdefault(chrom, []).append((start, end, value))
    vmax = 0.0
    n = 0
    for chrom in runs_by_chrom:
        runs = sorted(runs_by_chrom[chrom])
        merged = []
        for start, end, value in runs:
            if merged and start < merged[-1][1]:
                prev = merged[-1]
                merged[-1] = (prev[0], max(prev[1], end), max(prev[2], value))
            else:
                merged.append((start, end, value))
            vmax = max(vmax, value)
            n += 1
        runs_by_chrom[chrom] = merged
    out = SIG_DIR / f"{track_id}.sigbin"
    write_sigbin(out, runs_by_chrom)
    print(f"  {n} runs, {len(runs_by_chrom)} chroms, vmax={vmax:.3f} -> {out.name}")
    return {
        "id": track_id, "kind": "signal", "mark": mark, "organism": organism,
        "cell_type": cell_type, "condition": condition, "series": series,
        "format": "sigbin", "path": f"derived/signal/{track_id}.sigbin",
        "lifted_from": lifted_from, "n_runs": n, "value_max": round(vmax, 4),
    }


def main():
    wanted = set(sys.argv[1:])
    manifest = []
    for row in SOURCES:
        if wanted and row[0] not in wanted:
            continue
        entry = process(*row)
        if entry:
            manifest.append(entry)
    out = ROOT / "derived" / "browser_tracks.json"
    # merge into any existing manifest (e.g. partial reruns, human entries)
    existing = []
    if out.exists():
        try:
            existing = json.loads(io.open(out, encoding="utf-8").read()).get("signal_tracks", [])
        except ValueError:
            existing = []
    by_id = {t["id"]: t for t in existing}
    for e in manifest:
        by_id[e["id"]] = e
    merged = {"signal_tracks": [by_id[k] for k in sorted(by_id)]}
    io.open(out, "w", encoding="utf-8", newline="\n").write(json.dumps(merged, indent=1))
    print(f"manifest: {len(merged['signal_tracks'])} tracks -> {out}")


if __name__ == "__main__":
    main()
