#!/usr/bin/env python
"""Region-level contrasts.

rat Schwann injury vs sham: exact binomial count test on region pseudo-counts
derived from the quantification matrix (samples are pooled replicates, so
this is labeled quasi-statistical in outputs and the QC panel).

rat oligodendrocyte differentiation: peak counts per region per stage
(single sample per stage) with fold changes vs OPC; descriptive only.

Outputs TSVs under derived/contrasts/."""

import argparse
import bisect
import csv
import math
from collections import defaultdict
from pathlib import Path

from scipy.stats import binomtest

from common import ROOT, stage_line

LFC_THRESHOLD = 1.0
Q_THRESHOLD = 0.05
MIN_COUNT = 10  # pseudo-counts required before a gained/lost call is allowed


def bh_qvalues(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        val = min(prev, pvals[i] * n / rank)
        q[i] = val
        prev = val
    return q


def load_regions(org):
    regions = []
    with open(ROOT / "derived" / "regions" / f"{org}_gene_regions.tsv", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gid, name, rtype = row["region_id"].split("|")
            regions.append({
                "region_id": row["region_id"], "gene_id": gid, "gene_name": name,
                "type": rtype, "chrom": row["chrom"],
                "start": int(row["start"]), "end": int(row["end"]),
            })
    return regions


def load_matrix(org):
    path = ROOT / "derived" / "quant" / f"{org}_signal_matrix.tsv"
    cols, rows = [], {}
    with open(path, encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        cols = header[1:]
        for r in reader:
            rows[r[0]] = [float(x) for x in r[1:]]
    return cols, rows


def contrast_injury(regions, cols, rows, mark):
    ref_id = f"rat_sc__{mark}__sham__signal"
    tgt_id = f"rat_sc__{mark}__injury__signal"
    if ref_id not in cols or tgt_id not in cols:
        return None, 0
    iref, itgt = cols.index(ref_id), cols.index(tgt_id)
    results = []
    for r in regions:
        length = r["end"] - r["start"]
        ref = rows[r["region_id"]][iref]
        tgt = rows[r["region_id"]][itgt]
        c_ref = max(0, round(ref * length))
        c_tgt = max(0, round(tgt * length))
        lfc = math.log2((c_tgt + 1) / (c_ref + 1))
        if c_ref + c_tgt > 0:
            p = float(binomtest(c_tgt, c_ref + c_tgt, 0.5).pvalue)
        else:
            p = 1.0
        results.append({**r, "mean_ref": ref, "mean_tgt": tgt,
                        "c_ref": c_ref, "c_tgt": c_tgt, "lfc": lfc, "p": p})
    qs = bh_qvalues([x["p"] for x in results])
    for x, q in zip(results, qs):
        x["q"] = q
        enough = (x["c_ref"] + x["c_tgt"]) >= MIN_COUNT
        if x["q"] < Q_THRESHOLD and enough and x["lfc"] >= LFC_THRESHOLD:
            x["call"] = "gained"
        elif x["q"] < Q_THRESHOLD and enough and x["lfc"] <= -LFC_THRESHOLD:
            x["call"] = "lost"
        else:
            x["call"] = "ns"
    return results, sum(1 for x in results if x["call"] != "ns")


def count_peaks_per_region(regions, peaks_path):
    by_chrom = defaultdict(list)
    with open(peaks_path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 3:
                by_chrom[c[0]].append((int(c[1]), int(c[2])))
    starts, maxlens = {}, {}
    for chrom, pl in by_chrom.items():
        pl.sort()
        by_chrom[chrom] = pl
        starts[chrom] = [p[0] for p in pl]
        maxlens[chrom] = max((e - s for s, e in pl), default=0)
    counts = []
    for r in regions:
        chrom, s, e = r["chrom"], r["start"], r["end"]
        pl = by_chrom.get(chrom, [])
        n = 0
        if pl:
            i = bisect.bisect_left(starts[chrom], s - maxlens[chrom])
            st = starts[chrom]
            while i < len(pl) and st[i] < e:
                if pl[i][1] > s:
                    n += 1
                i += 1
        counts.append(n)
    return counts


def contrast_differentiation(regions, mark):
    stages = ["OPC", "iOL", "mOL"]
    stage_counts = {}
    for st in stages:
        path = ROOT / "derived" / "peaks" / f"rat_ol__{mark}__{st}__peaks.bed"
        if not path.exists():
            return None, 0
        stage_counts[st] = count_peaks_per_region(regions, path)
    results = []
    for i, r in enumerate(regions):
        c_opc = stage_counts["OPC"][i]
        row = {**r, "peaks_OPC": c_opc}
        for st in ("iOL", "mOL"):
            c = stage_counts[st][i]
            row[f"peaks_{st}"] = c
            row[f"lfc_{st}"] = math.log2((c + 1) / (c_opc + 1))
        row["call"] = "gained_mOL" if row["lfc_mOL"] >= LFC_THRESHOLD else (
            "lost_mOL" if row["lfc_mOL"] <= -LFC_THRESHOLD else "ns")
        results.append(row)
    return results, sum(1 for x in results if x["call"] != "ns")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(ROOT / "derived" / "contrasts"))
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    regions = load_regions("rat")

    for mark in ("H3K27ac", "H3K4me3"):
        matrix_path = ROOT / "derived" / "quant" / "rat_signal_matrix.tsv"
        if not matrix_path.exists():
            stage_line("contrasts", "WARN rat matrix missing; run quantify first")
            return
        cols, rows = load_matrix("rat")
        results, n_sig = contrast_injury(regions, cols, rows, mark)
        if results is None:
            stage_line("contrasts", f"WARN injury tracks missing for {mark}")
            continue
        out = out_dir / f"rat_sc_injury__{mark}.tsv"
        fields = ["region_id", "gene_id", "gene_name", "type", "mean_ref", "mean_tgt",
                  "c_ref", "c_tgt", "lfc", "p", "q", "call"]
        with open(out, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(results)
        stage_line("contrasts", f"rat_sc injury {mark}: {n_sig}/{len(results)} regions significant")

    for mark in ("H3K27ac", "H3K4me3"):
        results, n_sig = contrast_differentiation(regions, mark)
        if results is None:
            stage_line("contrasts", f"WARN differentiation peaks missing for {mark}")
            continue
        out = out_dir / f"rat_ol_differentiation__{mark}.tsv"
        fields = ["region_id", "gene_id", "gene_name", "type", "peaks_OPC", "peaks_iOL",
                  "peaks_mOL", "lfc_iOL", "lfc_mOL", "call"]
        with open(out, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(results)
        stage_line("contrasts", f"rat_ol differentiation {mark}: {n_sig}/{len(results)} regions changed (descriptive)")


if __name__ == "__main__":
    main()
