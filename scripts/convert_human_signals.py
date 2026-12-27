"""Convert the human_tn bigWigs into consolidated per-mark sigbin tracks.

Donors sit on mixed assemblies (some hg19, some GRCh38). Per donor:
  bigWigToBedGraph -> (hg19? liftover through hg19ToHg38) -> bedGraph on hg38
Then per mark, all donor bedGraphs are streamed into pooled 25bp cells
(sum of per-donor fold values where fold >= FLOOR; mean = sum / donors),
order-independent, and written as .sigbin. No sorting or bigWig rebuilds.
Manifest entries are appended to derived/browser_tracks.json.
"""
import io
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from build_browser_tracks import write_sigbin  # reuse the binary writer

FLOOR = 1.5
GRID = 25
TOOLS = os.path.join(ROOT, "data", "raw", "tools")
CLI = os.path.join(ROOT, "rust", "target", "release", "track-cli.exe")
if not os.path.exists(CLI):
    CLI = os.path.join(ROOT, "rust", "target", "release", "track-cli")
CHAIN_HG19 = os.path.join(TOOLS, "hg19ToHg38.over.chain.gz")
WORK = os.path.join(ROOT, "derived", "signal", "_work")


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


def prepare_donor(entry):
    """Return an hg38 bedGraph path for one donor, or None."""
    stem = os.path.splitext(entry["bigwig"])[0]
    src_bw = os.path.join(ROOT, "data", "raw", "human_tn", entry["bigwig"])
    raw_bg = os.path.join(WORK, f"{stem}.raw.bedGraph")
    if not os.path.exists(raw_bg) or os.path.getsize(raw_bg) == 0:
        print(f"{stem}: bigWigToBedGraph ({entry['assembly']}) ...", flush=True)
        if not run_wsl([wsl(os.path.join(TOOLS, "bigWigToBedGraph")), wsl(src_bw), wsl(raw_bg)], stem):
            return None
    if entry["assembly"] and entry["assembly"] != "GRCh38":
        lifted = os.path.join(WORK, f"{stem}.lifted.bedGraph")
        if not os.path.exists(lifted) or os.path.getsize(lifted) == 0:
            print(f"{stem}: liftover {entry['assembly']} -> GRCh38 ...", flush=True)
            r = subprocess.run([CLI, "liftover", "--input", raw_bg, "--chain", CHAIN_HG19,
                                "--output", lifted, "--min-match", "0.5"],
                               capture_output=True, text=True)
            if r.returncode != 0:
                print(f"{stem}: liftover FAILED: {r.stderr[:300]}", file=sys.stderr, flush=True)
                return None
            print("  " + (r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "(lifted)"), flush=True)
        return lifted
    return raw_bg


def convert(mark, donor_bgs, donors):
    print(f"{mark}: streaming {len(donor_bgs)} donor bedGraphs ...", flush=True)
    cells = {}  # chrom -> {cell: summed fold}
    n_lines = 0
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
    track_id = f"human_tn__{mark}__pooled__signal"
    out = os.path.join(ROOT, "derived", "signal", f"{track_id}.sigbin")
    write_sigbin(out, runs_by_chrom)
    print(f"{mark}: {n_lines} lines streamed, {total} runs, vmax={vmax:.2f} -> {os.path.basename(out)}", flush=True)
    return {
        "id": track_id, "kind": "signal", "mark": mark, "organism": "human",
        "cell_type": "Schwann cells (tibial nerve)", "condition": f"pooled donors ({', '.join(donors)})",
        "series": "ENCODE (pooled)", "format": "sigbin",
        "path": f"derived/signal/{track_id}.sigbin",
        "lifted_from": "hg19 donors lifted to GRCh38 where needed",
        "n_runs": total, "value_max": round(vmax, 4),
        "note": f"mean fold change over control (per-donor values at fold >= {FLOOR}, "
                f"summed then divided by {div} donors); {GRID}bp grid",
    }


def main():
    os.makedirs(WORK, exist_ok=True)
    filemap = json.load(open(os.path.join(ROOT, "derived", "human_tn_filemap.json"), encoding="utf-8"))
    by_mark = {}
    for e in filemap:
        by_mark.setdefault(e["mark"], []).append(e)
    manifest_path = os.path.join(ROOT, "derived", "browser_tracks.json")
    if os.path.exists(manifest_path):
        manifest = json.load(open(manifest_path, encoding="utf-8"))
    else:
        manifest = {"signal_tracks": []}
    manifest.setdefault("signal_tracks", [])
    for mark, entries in sorted(by_mark.items()):
        donors = []
        donor_bgs = []
        for e in entries:
            bg = prepare_donor(e)
            if bg:
                donor_bgs.append(bg)
                donors.append(e["donor"])
            else:
                print(f"skip donor {e['donor']} for {mark}", file=sys.stderr, flush=True)
        if len(donor_bgs) < 2:
            print(f"{mark}: only {len(donor_bgs)} donors usable, skipping", file=sys.stderr, flush=True)
            continue
        entry = convert(mark, donor_bgs, donors)
        if not entry:
            continue
        if os.path.exists(manifest_path):
            manifest = json.load(open(manifest_path, encoding="utf-8"))
            manifest.setdefault("signal_tracks", [])
        manifest["signal_tracks"] = [t for t in manifest["signal_tracks"] if t["id"] != entry["id"]]
        manifest["signal_tracks"].append(entry)
        json.dump(manifest, open(manifest_path, "w", encoding="utf-8"), indent=1)
    print("manifest updated")


if __name__ == "__main__":
    main()
