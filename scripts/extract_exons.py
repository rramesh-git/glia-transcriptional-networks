"""Extract per-gene exon structure from the Ensembl GTFs for the browser view.

Output: derived/exons/{organism}_exons.tsv
  gene_id, gene_name, chrom, strand, exon_start, exon_end  (one row per exon)
"""
import gzip
import io
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "derived" / "exons"
OUT.mkdir(parents=True, exist_ok=True)

GTFS = {
    "rat": ROOT / "data/raw/ref/Rattus_norvegicus.Rnor_6.0.98.gtf.gz",
    "human": ROOT / "data/raw/ref/Homo_sapiens.GRCh38.110.gtf.gz",
}

ATTR = re.compile(r'(\S+) "([^"]*)"')


def main():
    for organism, path in GTFS.items():
        if not path.exists():
            print(f"{organism}: GTF missing at {path}", file=sys.stderr)
            continue
        genes = {}  # gene_id -> [name, chrom, strand]
        rows = []
        n_exons = 0
        with gzip.open(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                chrom, _src, ftype, start, end, _score, strand, _frame, attrs = p[:9]
                if ftype not in ("gene", "exon"):
                    continue
                d = dict(ATTR.findall(attrs))
                gid = d.get("gene_id", "")
                if not gid:
                    continue
                if ftype == "gene":
                    genes[gid] = [d.get("gene_name", gid), chrom, strand]
                else:
                    rows.append((gid, int(start) - 1, int(end)))
                    n_exons += 1
        rows.sort(key=lambda r: (r[0], r[1]))
        out_path = OUT / f"{organism}_exons.tsv"
        with io.open(out_path, "w", encoding="utf-8", newline="\n") as out:
            out.write("gene_id\tgene_name\tchrom\tstrand\texon_start\texon_end\n")
            for gid, start, end in rows:
                name, chrom, strand = genes.get(gid, [gid, ".", "."])
                out.write(f"{gid}\t{name}\t{chrom}\t{strand}\t{start}\t{end}\n")
        print(f"{organism}: {len(genes)} genes, {n_exons} exons -> {out_path}")


if __name__ == "__main__":
    main()
