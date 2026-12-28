"""Convert the GSE239660 sorted-nuclei bigWigs (hg38, .1M-normalized) into
pooled per-cell-type H3K27ac sigbin tracks for the human OL views.

Donors: subjects 4-7, mature oligodendrocytes (MO) and OPCs, DLPFC.
Per donor: bigWigToBedGraph -> stream into pooled 25bp cells
(sum of values >= FLOOR; mean = sum / donors) -> write_sigbin.
Manifest entries appended to derived/browser_tracks.json.
"""
import io
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from build_browser_tracks import write_sigbin  # reuse the binary writer

FLOOR = 1.0
GRID = 25
TOOLS = os.path.join(ROOT, "data", "raw", "tools")
WORK = os.path.join(ROOT, "derived", "signal", "_work_ol")
SRC = os.path.join(ROOT, "data", "raw", "human_ol")

CELL_TYPES = {
    "MO": ("mature oligodendrocytes (DLPFC)", "pooled donors (subjects 4-7)"),
    "OPC": ("OPCs (DLPFC)", "pooled donors (subjects 4-7)"),
}


def wsl(path):
    p = os.path.abspath(path).replace("\\", "/")
    for drive in "CDEFGH":
        if p.startswith(drive + ":"):
            return "/mnt/" + drive.lower() + p[2:]
    return p


def run_wsl(args, log_prefix=""):
    cmd = ["wsl.exe", "-e"] + args
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"{log_prefix} FAILED: {r.stderr[:300]}", file=sys.stderr, flush=True)
        return False
    return True


def prepare(bg_name):
    stem = os.path.splitext(bg_name)[0]
    src_bw = os.path.join(SRC, bg_name)
    out_bg = os.path.join(WORK, f"{stem}.bedGraph")
    if not os.path.exists(out_bg) or os.path.getsize(out_bg) == 0:
        print(f"{stem}: bigWigToBedGraph ...", flush=True)
        if not run_wsl([wsl(os.path.join(TOOLS, "bigWigToBedGraph")), wsl(src_bw), wsl(out_bg)], stem):
            return None
    return out_bg


def convert(key, donor_bgs):
    cell_type, condition = CELL_TYPES[key]
    print(f"{key}: streaming {len(donor_bgs)} donor bedGraphs ...", flush=True)
    cells = {}
    n_lines = 0
    vmax_seen = 0.0
    for bg in donor_bgs:
        with io.open(bg, "r", errors="replace") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                try:
                    start, end, value = int(p[1]), int(p[2]), float(p[3])
                except ValueError:
                    continue
                n_lines += 1
                vmax_seen = max(vmax_seen, value)
                if value < FLOOR:
                    continue
                d = cells.setdefault(p[0], {})
                c0 = start // GRID
                c1 = (end - 1) // GRID
                if c1 - c0 < 8:
                    for c in range(c0, c1 + 1):
                        d[c] = d.get(c, 0.0) + value
                else:
                    step = max(1, (c1 - c0) // 2000)
                    for c in range(c0, c1 + 1, step):
                        d[c] = d.get(c, 0.0) + value
    div = max(1, len(donor_bgs))
    runs_by_chrom = {}
    total = 0
    vmax = 0.0
    for chrom, d in cells.items():
        runs = []
        for c in sorted(d):
            mean = d[c] / div
            if mean < FLOOR:
                continue
            s = c * GRID
            runs.append((s, s + GRID, mean))
            vmax = max(vmax, mean)
        if runs:
            runs_by_chrom[chrom] = runs
            total += len(runs)
    track_id = f"human_ol__H3K27ac__{key}__pooled__signal"
    out = os.path.join(ROOT, "derived", "signal", f"{track_id}.sigbin")
    write_sigbin(out, runs_by_chrom)
    print(f"{key}: {n_lines} lines, raw vmax {vmax_seen:.2f}, {total} runs, pooled vmax={vmax:.2f} "
          f"-> {os.path.basename(out)} ({os.path.getsize(out)} bytes)", flush=True)
    return {
        "id": track_id, "kind": "signal", "mark": "H3K27ac", "organism": "human",
        "cell_type": cell_type, "condition": condition,
        "series": "GSE239660 (pooled)", "format": "sigbin",
        "path": f"derived/signal/{track_id}.sigbin",
        "n_runs": total, "value_max": round(vmax, 4),
        "note": f"mean per-donor signal (1M-normalized values at >= {FLOOR}, summed then divided by {div} donors); "
                f"{GRID}bp grid; pooled across donors, aggregation disclosed",
    }


def main():
    os.makedirs(WORK, exist_ok=True)
    files = sorted(f for f in os.listdir(SRC) if f.endswith(".1M.bw"))
    by_key = {"MO": [], "OPC": []}
    for f in files:
        if "-MO." in f:
            by_key["MO"].append(f)
        elif "-OPC." in f:
            by_key["OPC"].append(f)
    print("MO donors:", by_key["MO"])
    print("OPC donors:", by_key["OPC"])

    manifest_path = os.path.join(ROOT, "derived", "browser_tracks.json")
    manifest = json.load(open(manifest_path, encoding="utf-8")) if os.path.exists(manifest_path) else {"signal_tracks": []}

    for key in ("MO", "OPC"):
        bgs = [prepare(f) for f in by_key[key]]
        bgs = [b for b in bgs if b]
        if not bgs:
            print(f"{key}: no usable bedGraphs, skipping", flush=True)
            continue
        entry = convert(key, bgs)
        manifest["signal_tracks"] = [t for t in manifest["signal_tracks"] if t["id"] != entry["id"]]
        manifest["signal_tracks"].append(entry)
        json.dump(manifest, open(manifest_path, "w", encoding="utf-8"), indent=1)
        print(f"manifest updated with {entry['id']}")


if __name__ == "__main__":
    main()
