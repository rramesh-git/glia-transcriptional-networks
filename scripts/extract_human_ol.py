#!/usr/bin/env python
"""Extract the human oligodendrocyte consensus peak set and the MO-vs-OPC
maturation contrast from the GSE239660 adult coverage table.

The table holds per-peak read counts for 5 adult OPC and 5 adult MO samples
(subjects 04-08; 09-13 are infants). Peaks are written as BED for the
conservation analysis and registered in the track manifest; the contrast
uses a summed-count exact binomial test with BH-FDR (replicates pooled; the
original study ran DESeq2 on this same count matrix)."""

import argparse
import csv
import json
import math
import re
import statistics
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest

from common import ROOT, stage_line
from contrasts import bh_qvalues

MIN_COUNT = 20
LFC_THRESHOLD = 1.0
Q_THRESHOLD = 0.05


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", default="data/raw/human_ol/GSE239660_adultMOOPC.cov.table.xlsx")
    args = ap.parse_args()

    df = pd.read_excel(ROOT / args.xlsx)
    opc_cols = [c for c in df.columns if c.endswith("-OPC")]
    mo_cols = [c for c in df.columns if c.endswith("-MO")]
    if not opc_cols or not mo_cols:
        raise SystemExit("expected -OPC and -MO count columns")

    peaks_out = ROOT / "derived" / "peaks" / "human_ol__H3K27ac__consensus__peaks.bed"
    peaks_out.parent.mkdir(parents=True, exist_ok=True)
    contrast_out = ROOT / "derived" / "contrasts" / "human_ol_maturation__H3K27ac.tsv"
    contrast_out.parent.mkdir(parents=True, exist_ok=True)

    records = df.to_dict("records")
    rows = []
    lens = []
    chroms = set()
    with open(peaks_out, "w", encoding="utf-8") as bed:
        for i, rec in enumerate(records):
            cstr = str(rec["peak_coordinates_hg38"])
            m = re.match(r"^(.+)_(\d+)_(\d+)$", cstr)
            if not m:
                continue
            chrom, start, end = m.group(1), int(m.group(2)), int(m.group(3))
            if end <= start:
                continue
            s_opc = sum(max(0.0, float(rec[c])) for c in opc_cols)
            s_mo = sum(max(0.0, float(rec[c])) for c in mo_cols)
            mean_opc, mean_mo = s_opc / len(opc_cols), s_mo / len(mo_cols)
            lfc = math.log2((mean_mo + 0.5) / (mean_opc + 0.5))
            total = int(s_opc + s_mo)
            if total > 0:
                p = float(binomtest(int(s_mo), total, 0.5).pvalue)
            else:
                p = 1.0
            bed.write(f"{chrom}\t{start}\t{end}\thOL_{i}\t{total}\t.\n")
            rows.append({
                "region_id": f"hOL_{i}", "gene_id": "", "gene_name": "", "type": "peak",
                "chrom": chrom, "start": start, "end": end,
                "mean_ref": round(mean_opc, 2), "mean_tgt": round(mean_mo, 2),
                "c_ref": int(s_opc), "c_tgt": int(s_mo),
                "lfc": round(lfc, 3), "p": p,
            })
            lens.append(end - start)
            chroms.add(chrom)

    qs = bh_qvalues([r["p"] for r in rows])
    for r, q in zip(rows, qs):
        r["q"] = q
        enough = (r["c_ref"] + r["c_tgt"]) >= MIN_COUNT
        if r["q"] < Q_THRESHOLD and enough and r["lfc"] >= LFC_THRESHOLD:
            r["call"] = "gained"
        elif r["q"] < Q_THRESHOLD and enough and r["lfc"] <= -LFC_THRESHOLD:
            r["call"] = "lost"
        else:
            r["call"] = "ns"

    fields = ["region_id", "gene_id", "gene_name", "type", "mean_ref", "mean_tgt",
              "c_ref", "c_tgt", "lfc", "p", "q", "call"]
    with open(contrast_out, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    # register the peak track so build_db and conservation pick it up
    mt_path = ROOT / "derived" / "manifest_tracks.json"
    mt = json.load(open(mt_path, encoding="utf-8"))
    tid = "human_ol__H3K27ac__consensus__peaks"
    if not any(t["id"] == tid for t in mt["tracks"]):
        mt["tracks"].append({
            "id": tid, "dataset": "human_ol", "mark": "H3K27ac",
            "condition": "consensus", "kind": "peaks", "parser": "xlsx",
            "path": "derived/peaks/human_ol__H3K27ac__consensus__peaks.bed",
            "source_build": "hg38", "n_records": len(rows),
            "n_chroms": len(chroms),
            "median_len": int(statistics.median(lens)) if lens else 0,
            "series": "GSE239660",
        })
        with open(mt_path, "w", encoding="utf-8") as f:
            json.dump(mt, f, indent=1)

    n_sig = sum(1 for r in rows if r["call"] != "ns")
    stage_line(
        "human_ol",
        f"{len(rows)} consensus peaks -> {peaks_out.name}; maturation contrast "
        f"{n_sig} significant ({sum(1 for r in rows if r['call'] == 'gained')} MO-gained, "
        f"{sum(1 for r in rows if r['call'] == 'lost')} MO-lost) -> {contrast_out.name}",
    )


if __name__ == "__main__":
    main()
