#!/usr/bin/env python
"""Parse Ensembl GTFs into gene tables and quantification regions:
promoter = TSS +/- 2 kb, body = gene span. Output TSVs under
derived/regions/ with UCSC-style chromosome names."""

import argparse
import gzip
import re
from pathlib import Path

import yaml

from common import ROOT, stage_line

ATTR = re.compile(r'(\w+) "([^"]+)"')
PROMOTER_BP = 2000
BIOTYPES = {"protein_coding", "lncRNA"}


def norm_chrom(c):
    low = str(c).lower()
    if low in ("mt", "m", "mito"):
        return "chrM"
    if low.startswith("chr"):
        return "chr" + str(c)[3:]
    return "chr" + str(c)


def parse_gtf(path):
    genes = []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = dict(ATTR.findall(p[8]))
            gid = attrs.get("gene_id", "")
            if not gid:
                continue
            if attrs.get("gene_biotype", "") not in BIOTYPES:
                continue
            strand = p[6] if p[6] in "+-" else "."
            genes.append((
                gid, attrs.get("gene_name", ""), norm_chrom(p[0]),
                int(p[3]) - 1, int(p[4]), strand,
            ))
    return genes


def write_outputs(genes, organism, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    genes_tsv = out_dir / f"{organism}_genes.tsv"
    regions_tsv = out_dir / f"{organism}_gene_regions.tsv"
    n_regions = 0
    with open(genes_tsv, "w", encoding="utf-8") as gf, \
            open(regions_tsv, "w", encoding="utf-8") as rf:
        gf.write("gene_id\tgene_name\tchrom\tstart\tend\tstrand\n")
        rf.write("region_id\tchrom\tstart\tend\n")
        for gid, name, chrom, start, end, strand in genes:
            gf.write(f"{gid}\t{name}\t{chrom}\t{start}\t{end}\t{strand}\n")
            tss = start if strand == "+" else end
            ps, pe = max(0, tss - PROMOTER_BP), tss + PROMOTER_BP
            rf.write(f"{gid}|{name}|promoter\t{chrom}\t{ps}\t{pe}\n")
            n_regions += 1
            if end > start:
                rf.write(f"{gid}|{name}|body\t{chrom}\t{start}\t{end}\n")
                n_regions += 1
    return len(genes), n_regions


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(ROOT / "config" / "datasets.yaml"))
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config, encoding="utf-8"))
    out_dir = ROOT / "derived" / "regions"
    for org in ("rat", "human"):
        g = cfg["genomes"]["gene_annotation"][org]
        path = ROOT / "data" / "raw" / "ref" / g["url"].rsplit("/", 1)[-1]
        if not path.exists():
            stage_line("regions", f"WARN missing GTF for {org}: {path}")
            continue
        genes = parse_gtf(path)
        n_genes, n_regions = write_outputs(genes, org, out_dir)
        stage_line("regions", f"{org}: {n_genes} genes, {n_regions} regions")


if __name__ == "__main__":
    main()
