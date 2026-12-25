#!/usr/bin/env python
"""liftOver containment conservation between rat and human peak sets.

For each configured pair and mark: the rat rn6 peak set is lifted to hg38
(rn6ToHg38, min_match from config); a lifted interval is conserved when at
least the configured fraction of it lies inside a single merged human peak.
The human set is lifted back (hg38ToRn6) to measure reverse mappability.
Conserved intervals go to derived/conservation/conserved__<pair>__<mark>.bed
and statistics (binomial enrichment against human peak genomic coverage) to
derived/conservation/stats.json."""

import argparse
import bisect
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

from scipy.stats import binomtest

from common import ROOT, load_config, stage_line

GENOME_HG38_BP = 3_100_000_000


def track_cli():
    exe = ROOT / "rust" / "target" / "release" / "track-cli.exe"
    if not exe.exists():
        exe = ROOT / "rust" / "target" / "release" / "track-cli"
    return exe


def sh_capture(args):
    res = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stdout)
        print(res.stderr)
        raise SystemExit(f"command failed: {' '.join(str(a) for a in args)}")
    return res.stdout


def merge_beds(paths, out_path):
    recs = []
    for p in paths:
        with open(p, encoding="utf-8") as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) >= 3:
                    recs.append((c[0], int(c[1]), int(c[2])))
    recs.sort()
    merged = []
    for chrom, s, e in recs:
        if merged and merged[-1][0] == chrom and s <= merged[-1][2]:
            if e > merged[-1][2]:
                merged[-1] = [chrom, merged[-1][1], e]
        else:
            merged.append([chrom, s, e])
    total_bp = sum(e - s for _, s, e in merged)
    with open(out_path, "w", encoding="utf-8") as f:
        for chrom, s, e in merged:
            f.write(f"{chrom}\t{s}\t{e}\tu_{chrom}_{s}\t0\t.\n")
    return len(merged), total_bp


def contained_overlap(a_path, b_path, frac, out_path):
    """A-side containment: an a-interval is conserved when >= `frac` of its
    length lies inside a single b-interval; the largest such b wins."""
    b_by = defaultdict(list)
    with open(b_path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 3:
                b_by[c[0]].append((int(c[1]), int(c[2]), c[3] if len(c) > 3 else ""))
    starts, maxlens = {}, {}
    for chrom, pl in b_by.items():
        pl.sort()
        starts[chrom] = [p[0] for p in pl]
        maxlens[chrom] = max((e - s for s, e, _ in pl), default=0)
    n_a = 0
    hits = []
    with open(a_path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            n_a += 1
            chrom, s, e = c[0], int(c[1]), int(c[2])
            length = e - s
            if length <= 0:
                continue
            pl = b_by.get(chrom)
            best = None
            if pl:
                st = starts[chrom]
                i = bisect.bisect_left(st, s - maxlens[chrom])
                while i < len(pl) and st[i] < e:
                    ps, pe, pn = pl[i]
                    ov = min(e, pe) - max(s, ps)
                    if ov > 0 and ov >= frac * length and (best is None or ov > best[0]):
                        best = (ov, pn)
                    i += 1
            if best is not None:
                aname = c[3] if len(c) > 3 else "a"
                hits.append((chrom, s, e, f"{aname}|{best[1]}", best[0]))
    with open(out_path, "w", encoding="utf-8") as f:
        for chrom, s, e, name, ov in hits:
            f.write(f"{chrom}\t{s}\t{e}\t{name}\t{ov}\t.\n")
    return n_a, len(hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(ROOT / "config" / "datasets.yaml"))
    args = ap.parse_args()
    cfg = load_config(args.config)
    cons = cfg["conservation"]
    params = cons["parameters"]
    min_match = float(params["lift_min_match"])
    min_frac = float(params["min_overlap_fraction"])
    cli = track_cli()
    out_dir = ROOT / "derived" / "conservation"
    out_dir.mkdir(parents=True, exist_ok=True)
    chain_f2h = ROOT / "data" / "raw" / "ref" / "rn6ToHg38.over.chain.gz"
    chain_h2f = ROOT / "data" / "raw" / "ref" / "hg38ToRn6.over.chain.gz"

    stats = {"parameters": params, "pairs": {}}
    for pair in cons["pairs"]:
        pid, rat_ds, human_ds = pair["id"], pair["rat"], pair["human"]
        rat_cond = pair.get("rat_condition", "")
        stats["pairs"][pid] = {}
        for mark in pair["marks"]:
            hfiles = sorted((ROOT / "derived" / "peaks").glob(f"{human_ds}__{mark}__*__peaks.bed"))
            if not hfiles:
                stats["pairs"][pid][mark] = {"status": "pending-human-peaks"}
                stage_line("conservation", f"{pid}/{mark}: PENDING (no human peak set yet)")
                continue
            union = out_dir / f"human_union__{human_ds}__{mark}.bed"
            n_human, human_bp = merge_beds(hfiles, union)

            rbed = ROOT / "derived" / "peaks_rn6" / f"{rat_ds}__{mark}__{rat_cond}__peaks.bed"
            if not rbed.exists():
                cands = sorted((ROOT / "derived" / "peaks_rn6").glob(f"{rat_ds}__{mark}__*__peaks.bed"))
                if not cands:
                    stats["pairs"][pid][mark] = {"status": "pending-rat-peaks"}
                    stage_line("conservation", f"{pid}/{mark}: PENDING (no rat peak set)")
                    continue
                rbed = cands[0]

            lifted = out_dir / f"lifted__{pid}__{mark}.bed"
            log = sh_capture([
                str(cli), "liftover", "--input", str(rbed), "--chain", str(chain_f2h),
                "--output", str(lifted), "--min-match", str(min_match),
            ])
            m = re.search(r"(\d+) in, (\d+) lifted \((\d+)%\)", log)
            n_rat, n_lifted, lift_rate = (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else (0, 0, 0)

            conserved = out_dir / f"conserved__{pid}__{mark}.bed"
            n_a, n_cons = contained_overlap(lifted, union, min_frac, conserved)
            pct = 100.0 * n_cons / max(n_a, 1)

            reverse = out_dir / f"reverse_lift__{pid}__{mark}.bed"
            log3 = sh_capture([
                str(cli), "liftover", "--input", str(union), "--chain", str(chain_h2f),
                "--output", str(reverse), "--min-match", str(min_match),
            ])
            m3 = re.search(r"(\d+) in, (\d+) lifted \((\d+)%\)", log3)
            rev_rate = int(m3.group(3)) if m3 else 0

            cov = human_bp / GENOME_HG38_BP
            if n_a > 0 and 0.0 < cov < 1.0:
                p_binom = float(binomtest(n_cons, n_a, cov, alternative="greater").pvalue)
            else:
                p_binom = 1.0
            stats["pairs"][pid][mark] = {
                "status": "ok",
                "rat_peaks": n_rat, "rat_condition": rat_cond,
                "lifted_peaks": n_lifted, "lift_rate": lift_rate,
                "human_peaks": n_human, "human_coverage": round(cov, 5),
                "conserved": n_cons, "conserved_frac_of_lifted": round(n_cons / max(n_a, 1), 4),
                "reverse_lift_rate": rev_rate,
                "binom_p": p_binom,
                "conserved_file": str(conserved.relative_to(ROOT)),
            }
            stage_line(
                "conservation",
                f"{pid}/{mark}: {n_lifted}/{n_rat} lifted ({lift_rate}%), "
                f"{n_cons}/{n_a} pieces conserved ({pct:.1f}%), coverage {cov * 100:.1f}%, "
                f"reverse {rev_rate}%, p={p_binom:.2e}",
            )

    with open(out_dir / "stats.json", "w", encoding="utf-8") as f:
        json.dump(stats, f, indent=1)
    n_ok = sum(1 for p in stats["pairs"].values() for m in p.values() if m.get("status") == "ok")
    stage_line("conservation", f"{n_ok} pair/mark combinations analyzed -> {out_dir.name}/stats.json")


if __name__ == "__main__":
    main()
