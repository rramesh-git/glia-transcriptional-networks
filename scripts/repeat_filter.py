#!/usr/bin/env python
"""Filter contrast calls in repetitive regions.

Downloads the UCSC rn6 RepeatMasker table if absent, computes each called
region's repeat overlap fraction, and demotes gained/lost calls whose region
is >= 50% repeat sequence to 'ns' (flagged via the repeat_filtered column).
Rewrites the rat contrast TSVs in place; rerun build_db afterwards."""

import argparse
import gzip
import ssl
import urllib.request
from collections import defaultdict
from pathlib import Path

from common import ROOT, stage_line

RMSK_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/rn6/database/rmsk.txt.gz"
RMSK_PATH = ROOT / "data" / "raw" / "ref" / "rmsk.txt.gz"
REPEAT_FRAC = 0.5
UA = {"User-Agent": "histone-modification-explorer/0.1"}


def load_repeats():
    if not RMSK_PATH.exists():
        RMSK_PATH.parent.mkdir(parents=True, exist_ok=True)
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        req = urllib.request.Request(RMSK_URL, headers=UA)
        with urllib.request.urlopen(req, timeout=600, context=ctx) as r, open(RMSK_PATH, "wb") as f:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                f.write(chunk)
    by_chrom = defaultdict(list)
    with gzip.open(RMSK_PATH, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 8:
                try:
                    by_chrom[p[5]].append((int(p[6]), int(p[7])))
                except ValueError:
                    continue
    for chrom, ivs in by_chrom.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                if e > merged[-1][1]:
                    merged[-1] = [merged[-1][0], e]
            else:
                merged.append([s, e])
        by_chrom[chrom] = merged
    return by_chrom


def repeat_overlap_bp(by_chrom, chrom, start, end):
    import bisect
    ivs = by_chrom.get(chrom)
    if not ivs or end <= start:
        return 0
    starts = [iv[0] for iv in ivs]
    maxlen = max(iv[1] - iv[0] for iv in ivs)
    i = bisect.bisect_left(starts, start - maxlen)
    total = 0
    while i < len(ivs) and ivs[i][0] < end:
        s = max(start, ivs[i][0])
        e = min(end, ivs[i][1])
        if e > s:
            total += e - s
        i += 1
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", default="derived/regions/rat_gene_regions.tsv")
    args = ap.parse_args()

    coords = {}
    with open(ROOT / args.regions, encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] != "region_id" and len(p) >= 4:
                coords[p[0]] = (p[1], int(p[2]), int(p[3]))

    by_chrom = load_repeats()
    stage_line("repeat_filter", f"repeatmasker: {sum(len(v) for v in by_chrom.values())} merged intervals")

    for path in sorted((ROOT / "derived" / "contrasts").glob("rat_*.tsv")):
        lines = open(path, encoding="utf-8").read().splitlines()
        if not lines:
            continue
        header = lines[0].split("\t")
        if "repeat_filtered" not in header:
            header.append("repeat_filtered")
        ix = {c: i for i, c in enumerate(header)}
        demoted = 0
        kept = 0
        out = ["\t".join(header)]
        for line in lines[1:]:
            p = line.split("\t")
            if len(p) < len(header) - 1:
                out.append(line + "\t0")
                continue
            call = p[ix["call"]]
            region_id = p[ix["region_id"]]
            flagged = 0
            if call in ("gained", "lost") and region_id in coords:
                chrom, start, end = coords[region_id]
                ov = repeat_overlap_bp(by_chrom, chrom, start, end)
                if (end - start) > 0 and ov / (end - start) >= REPEAT_FRAC:
                    p[ix["call"]] = "ns"
                    demoted += 1
                    flagged = 1
                else:
                    kept += 1
            p.extend(["0"] * (len(header) - len(p)))
            p[-1] = str(flagged)
            out.append("\t".join(p))
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write("\n".join(out) + "\n")
        stage_line("repeat_filter", f"{path.name}: {kept} calls kept, {demoted} demoted (>= {REPEAT_FRAC:.0%} repeat)")


if __name__ == "__main__":
    main()
