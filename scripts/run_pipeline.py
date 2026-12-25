#!/usr/bin/env python
"""Stage driver for the ingestion pipeline: resolve -> download ->
standardize -> liftover -> verify. Windows-native execution path; the
Snakemake DAG in workflow/ mirrors these stages for Linux/WSL2.

  python scripts/run_pipeline.py --stage all
  python scripts/run_pipeline.py --stage resolve
  ...
"""

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

from common import ROOT, load_manifest, save_json, stage_line

PY = sys.executable


def sh(args, capture=False):
    res = subprocess.run(args, cwd=ROOT, capture_output=capture, text=True)
    if res.returncode != 0:
        if capture:
            print(res.stdout)
            print(res.stderr, file=sys.stderr)
        raise SystemExit(res.returncode)
    return res.stdout if capture else ""


def stage_resolve():
    sh([PY, "scripts/resolve_sources.py"])


def stage_download():
    sh([PY, "scripts/download.py"])


def stage_standardize():
    sh([PY, "scripts/standardize.py"])


def track_cli():
    exe = ROOT / "rust" / "target" / "release" / "track-cli.exe"
    if not exe.exists():
        exe = ROOT / "rust" / "target" / "release" / "track-cli"
    if not exe.exists():
        raise SystemExit("track-cli not built; run cargo build --release -p track-cli")
    return exe


def stage_liftover():
    """Lift every rat peak track onto rn6, trying rn5 and rn4 chains and
    keeping the better mapping rate per track."""
    mt = json.load(open(ROOT / "derived" / "manifest_tracks.json"))
    cli = track_cli()
    out_dir = ROOT / "derived" / "peaks_rn6"
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = ROOT / "derived" / "peaks_lift_probe"
    report = {}
    for t in mt["tracks"]:
        if t["kind"] != "peaks" or t["dataset"] not in ("rat_sc", "rat_ol"):
            continue
        src = ROOT / t["path"]
        best = None
        for chain_name in ("rn5ToRn6", "rn4ToRn6"):
            chain = ROOT / "data" / "raw" / "ref" / f"{chain_name}.over.chain.gz"
            if not chain.exists():
                continue
            probe = tmp_dir / f"{t['id']}__{chain_name}.bed"
            out = sh(
                [str(cli), "liftover", "--input", str(src), "--chain", str(chain),
                 "--output", str(probe), "--min-match", "0.1"],
                capture=True,
            )
            m = re.search(r"(\d+) in, (\d+) lifted \((\d+)%\)", out)
            if not m:
                continue
            lifted, total, rate = int(m.group(2)), int(m.group(1)), int(m.group(3))
            if best is None or rate > best[0]:
                best = (rate, chain_name, lifted, total, str(probe))
        if best is None:
            report[t["id"]] = {"error": "no chain file"}
            continue
        rate, chain_name, lifted, total, probe = best
        final = out_dir / f"{t['id']}.bed"
        final.write_bytes(Path(probe).read_bytes())
        report[t["id"]] = {"chain": chain_name, "rate": rate, "lifted": lifted, "total": total}
        stage_line("liftover", f"{t['id']}: {rate}% via {chain_name} -> {final.name}")
    for p in tmp_dir.glob("*.bed"):
        p.unlink()
    tmp_dir.rmdir()
    save_json(ROOT / "derived" / "liftover_report.json", report)
    rates = [v.get("rate", 0) for v in report.values()]
    stage_line(
        "liftover",
        f"{len(report)} rat tracks lifted onto rn6; median rate "
        f"{sorted(rates)[len(rates) // 2] if rates else 0}%",
    )


def stage_regions():
    sh([PY, "scripts/prepare_regions.py"])


def stage_quantify():
    sh([PY, "scripts/quantify.py"])


def stage_conservation():
    sh([PY, "scripts/conservation.py"])


def stage_contrasts():
    sh([PY, "scripts/contrasts.py"])


def stage_build_db():
    sh([PY, "scripts/build_db.py"])


def stage_verify():
    mt = json.load(open(ROOT / "derived" / "manifest_tracks.json"))
    lr = json.load(open(ROOT / "derived" / "liftover_report.json"))
    problems = []
    peaks = [t for t in mt["tracks"] if t["kind"] == "peaks"]
    for t in peaks:
        if t.get("n_records", 0) == 0:
            problems.append(f"{t['id']}: empty")
    for tid, v in lr.items():
        if v.get("rate", 0) < 50:
            problems.append(f"{tid}: lift rate {v.get('rate')}% < 50")
    chains = list((ROOT / "data" / "raw" / "ref").glob("*.over.chain.gz"))
    stage_line(
        "verify",
        f"{len(peaks)} peak tracks, {len(lr)} lifted, {len(chains)} chains, "
        f"{len(mt['tracks'])} total tracks",
    )
    for p in problems:
        print(f"    PROBLEM {p}")
    print(f"    {'FAIL' if problems else 'PASS'}: ingestion pipeline")
    if problems:
        raise SystemExit(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "resolve", "download", "standardize", "liftover",
                             "regions", "quantify", "conservation", "contrasts",
                             "build_db", "verify"])
    args = ap.parse_args()
    stages = {
        "resolve": stage_resolve,
        "download": stage_download,
        "standardize": stage_standardize,
        "liftover": stage_liftover,
        "regions": stage_regions,
        "quantify": stage_quantify,
        "conservation": stage_conservation,
        "contrasts": stage_contrasts,
        "build_db": stage_build_db,
        "verify": stage_verify,
    }
    order = ["resolve", "download", "standardize", "liftover", "regions",
             "quantify", "conservation", "contrasts", "build_db", "verify"]
    for name in (order if args.stage == "all" else [args.stage]):
        stages[name]()


if __name__ == "__main__":
    main()
