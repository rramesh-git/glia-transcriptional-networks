#!/usr/bin/env python
"""Quantify text signal tracks (bedGraph, wig) over gene regions with
track-cli, then join per-track outputs into one matrix per organism under
derived/quant/. bigWig tracks are deferred to the bigtools phase."""

import argparse
import csv
import json
import re
import subprocess
from pathlib import Path

from common import ROOT, stage_line


def track_cli():
    exe = ROOT / "rust" / "target" / "release" / "track-cli.exe"
    if not exe.exists():
        exe = ROOT / "rust" / "target" / "release" / "track-cli"
    if not exe.exists():
        raise SystemExit("track-cli not built; run cargo build --release -p track-cli")
    return exe


def sh_capture(args):
    res = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stdout)
        print(res.stderr)
        raise SystemExit(f"command failed: {' '.join(str(a) for a in args)}")
    return res.stdout


def organism_of(track_id):
    if track_id.startswith("rat_"):
        return "rat"
    if track_id.startswith("human_"):
        return "human"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tracks", default=str(ROOT / "derived" / "manifest_tracks.json"))
    ap.add_argument("--out-dir", default=str(ROOT / "derived" / "quant"))
    args = ap.parse_args()
    mt = json.load(open(args.tracks, encoding="utf-8"))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cli = track_cli()

    signals = [
        t for t in mt["tracks"]
        if t["kind"] == "signal" and t.get("format") in ("bedgraph", "wig")
    ]
    stage_line("quantify", f"{len(signals)} text signal tracks to quantify")

    per_track = {}
    for t in signals:
        org = organism_of(t["id"])
        if org is None:
            continue
        regions = ROOT / "derived" / "regions" / f"{org}_gene_regions.tsv"
        if not regions.exists():
            stage_line("quantify", f"WARN no regions for {org}; run prepare_regions first")
            continue
        out_tsv = out_dir / f"{t['id']}.tsv"
        log = sh_capture([
            str(cli), "quant-regions",
            "--regions", str(regions),
            "--signal", str(ROOT / t["path"]),
            "--output", str(out_tsv),
        ])
        m = re.search(r"(\d+) regions", log)
        n = int(m.group(1)) if m else 0
        covered = 0
        with open(out_tsv, encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if int(row["covered_bp"]) > 0:
                    covered += 1
        per_track[t["id"]] = (org, out_tsv)
        stage_line(
            "quantify",
            f"{t['id']}: {n} regions, {100.0 * covered / max(n, 1):.1f}% covered",
        )

    for org in ("rat", "human"):
        tracks = sorted(tid for tid, (o, _) in per_track.items() if o == org)
        if not tracks:
            continue
        rows = {}
        region_order = []
        for tid in tracks:
            with open(per_track[tid][1], encoding="utf-8") as f:
                for row in csv.DictReader(f, delimiter="\t"):
                    rid = row["region_id"]
                    if rid not in rows:
                        rows[rid] = {}
                        region_order.append(rid)
                    rows[rid][tid] = row["mean"]
        matrix = out_dir / f"{org}_signal_matrix.tsv"
        with open(matrix, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["region_id"] + tracks)
            for rid in region_order:
                w.writerow([rid] + [rows[rid].get(t, "0") for t in tracks])
        stage_line("quantify", f"{org} matrix: {len(rows)} regions x {len(tracks)} tracks -> {matrix.name}")


if __name__ == "__main__":
    main()
