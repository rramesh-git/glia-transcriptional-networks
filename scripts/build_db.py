#!/usr/bin/env python
"""Assemble derived/explorer.db (SQLite), the single database the API will
serve: tracks, genes, regions, canonical peak sets, quantification matrix,
conservation results, contrasts, and metadata."""

import argparse
import csv
import json
import sqlite3
from pathlib import Path

from common import ROOT, stage_line

DB_VERSION = "1"


def create_schema(db):
    db.executescript("""
    CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
    CREATE TABLE tracks (
        id TEXT PRIMARY KEY, dataset TEXT, mark TEXT, condition TEXT,
        kind TEXT, n_records INTEGER, canonical_build TEXT,
        peaks_path TEXT, series TEXT);
    CREATE TABLE genes (
        organism TEXT, gene_id TEXT, gene_name TEXT, chrom TEXT,
        start INTEGER, end INTEGER, strand TEXT,
        PRIMARY KEY (organism, gene_id));
    CREATE TABLE regions (
        region_id TEXT PRIMARY KEY, organism TEXT, gene_id TEXT, gene_name TEXT,
        region_type TEXT, chrom TEXT, start INTEGER, end INTEGER);
    CREATE INDEX idx_regions_gene ON regions (gene_name);
    CREATE TABLE peaks (
        track_id TEXT, chrom TEXT, start INTEGER, end INTEGER,
        name TEXT, score REAL);
    CREATE INDEX idx_peaks ON peaks (track_id, chrom, start);
    CREATE TABLE quant (
        region_id TEXT, track_id TEXT, mean REAL, max REAL, covered_bp INTEGER);
    CREATE INDEX idx_quant_track ON quant (track_id);
    CREATE INDEX idx_quant_region ON quant (region_id);
    CREATE TABLE conservation_stats (
        pair TEXT, mark TEXT, rat_condition TEXT, rat_peaks INTEGER,
        lifted_peaks INTEGER, lift_rate INTEGER, human_peaks INTEGER,
        conserved INTEGER, conserved_frac REAL,        reverse_lift_rate INTEGER,
        pvalue REAL, status TEXT);
    CREATE TABLE conserved_regions (
        pair TEXT, mark TEXT, chrom TEXT, start INTEGER, end INTEGER,
        rat_name TEXT, human_name TEXT, overlap_bp INTEGER);
    CREATE INDEX idx_conserved ON conserved_regions (pair, mark, chrom, start);
    CREATE TABLE contrast_results (
        contrast TEXT, region_id TEXT, gene_name TEXT, region_type TEXT,
        lfc REAL, pvalue REAL, qvalue REAL, mean_a REAL, mean_b REAL, call TEXT);
    CREATE INDEX idx_contrast ON contrast_results (contrast, qvalue);
    """)


def load_tracks(db):
    mt = json.load(open(ROOT / "derived" / "manifest_tracks.json", encoding="utf-8"))
    rows = []
    for t in mt["tracks"]:
        canonical = None
        if t["kind"] == "peaks":
            if t["dataset"] in ("rat_sc", "rat_ol"):
                p = ROOT / "derived" / "peaks_rn6" / f"{t['id']}.bed"
                if p.exists():
                    canonical = ("rn6", str(p.relative_to(ROOT)))
            else:
                canonical = (t.get("source_build") or "hg38", t["path"])
        rows.append((
            t["id"], t.get("dataset"), t.get("mark"), t.get("condition"), t["kind"],
            t.get("n_records"), canonical[0] if canonical else None,
            canonical[1] if canonical else None, t.get("series"),
        ))
    db.executemany("INSERT INTO tracks VALUES (?,?,?,?,?,?,?,?,?)", rows)
    return len(rows)


def load_genes_regions(db):
    n_genes = n_regions = 0
    for org in ("rat", "human"):
        gt = ROOT / "derived" / "regions" / f"{org}_genes.tsv"
        rt = ROOT / "derived" / "regions" / f"{org}_gene_regions.tsv"
        if not gt.exists():
            continue
        with open(gt, encoding="utf-8") as f:
            db.executemany(
                "INSERT INTO genes VALUES (?,?,?,?,?,?,?)",
                [(org, r[0], r[1], r[2], int(r[3]), int(r[4]), r[5]) for r in csv.reader(f, delimiter="\t") if r[0] != "gene_id"],
            )
        n_genes += sum(1 for _ in open(gt, encoding="utf-8")) - 1
        with open(rt, encoding="utf-8") as f:
            db.executemany(
                "INSERT INTO regions VALUES (?,?,?,?,?,?,?,?)",
                [(r[0], org, *[x for x in r[0].split("|")[:2]], r[0].split("|")[2], r[1], int(r[2]), int(r[3]))
                 for r in csv.reader(f, delimiter="\t") if r[0] != "region_id"],
            )
        n_regions += sum(1 for _ in open(rt, encoding="utf-8")) - 1
    return n_genes, n_regions


def load_peaks(db):
    total = 0
    for t in db.execute("SELECT id, peaks_path FROM tracks WHERE peaks_path IS NOT NULL"):
        track_id, path = t
        rows = []
        with open(ROOT / path, encoding="utf-8") as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) >= 3:
                    rows.append((track_id, c[0], int(c[1]), int(c[2]),
                                 c[3] if len(c) > 3 else "", float(c[4]) if len(c) > 4 else 0.0))
        db.executemany("INSERT INTO peaks VALUES (?,?,?,?,?,?)", rows)
        total += len(rows)
    return total


def load_quant(db):
    total = 0
    for org in ("rat", "human"):
        path = ROOT / "derived" / "quant" / f"{org}_signal_matrix.tsv"
        if not path.exists():
            continue
        with open(path, encoding="utf-8") as f:
            reader = csv.reader(f, delimiter="\t")
            tracks = next(reader)[1:]
            rows = []
            for r in reader:
                for tid, v in zip(tracks, r[1:]):
                    rows.append((r[0], tid, float(v), float(v), 0))
            db.executemany("INSERT INTO quant VALUES (?,?,?,?,?)", rows)
            total += len(rows)
    return total


def load_conservation(db):
    stats_path = ROOT / "derived" / "conservation" / "stats.json"
    if not stats_path.exists():
        return 0, 0
    stats = json.load(open(stats_path, encoding="utf-8"))
    n_stats = n_regions = 0
    for pair, marks in stats["pairs"].items():
        for mark, s in marks.items():
            db.execute(
                "INSERT INTO conservation_stats VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                (pair, mark, s.get("rat_condition"), s.get("rat_peaks"),
                 s.get("lifted_peaks"), s.get("lift_rate"), s.get("human_peaks"),
                 s.get("conserved"), s.get("conserved_frac_of_lifted"),
                 s.get("reverse_lift_rate"), s.get("binom_p"), s.get("status")),
            )
            n_stats += 1
            cfile = s.get("conserved_file")
            if cfile and (ROOT / cfile).exists():
                rows = []
                with open(ROOT / cfile, encoding="utf-8") as f:
                    for line in f:
                        c = line.rstrip("\n").split("\t")
                        if len(c) >= 5:
                            names = c[3].split("|") if len(c) > 3 and "|" in c[3] else (c[3], c[3])
                            rows.append((pair, mark, c[0], int(c[1]), int(c[2]),
                                         names[0], names[-1], int(float(c[4]))))
                db.executemany("INSERT INTO conserved_regions VALUES (?,?,?,?,?,?,?,?)", rows)
                n_regions += len(rows)
    return n_stats, n_regions


def load_contrasts(db):
    total = 0
    cdir = ROOT / "derived" / "contrasts"
    for path in sorted(cdir.glob("*.tsv")):
        contrast = path.stem
        rows = []
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("p") is not None:
                    rows.append((contrast, r["region_id"], r["gene_name"], r["type"],
                                 float(r["lfc"]), float(r["p"]), float(r["q"]),
                                 float(r["mean_ref"]), float(r["mean_tgt"]), r["call"]))
                else:
                    lfc = float(r["lfc_mOL"])
                    rows.append((contrast, r["region_id"], r["gene_name"], r["type"],
                                 lfc, None, None,
                                 float(r["peaks_OPC"]), float(r["peaks_mOL"]), r["call"]))
        db.executemany("INSERT INTO contrast_results VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
        total += len(rows)
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "derived" / "explorer.db"))
    args = ap.parse_args()
    out = Path(args.out)
    if out.exists():
        out.unlink()
    db = sqlite3.connect(out)
    create_schema(db)

    n_tracks = load_tracks(db)
    n_genes, n_regions = load_genes_regions(db)
    n_peaks = load_peaks(db)
    n_quant = load_quant(db)
    n_cstats, n_cregions = load_conservation(db)
    n_contrasts = load_contrasts(db)
    import time
    db.execute("INSERT INTO meta VALUES ('schema_version', ?)", (DB_VERSION,))
    db.execute("INSERT INTO meta VALUES ('generated', ?)", (time.strftime("%Y-%m-%dT%H:%M:%S"),))
    db.commit()
    db.execute("ANALYZE")
    db.commit()
    db.close()

    stage_line(
        "build_db",
        f"tracks={n_tracks} genes={n_genes} regions={n_regions} peaks={n_peaks} "
        f"quant={n_quant} conservation_stats={n_cstats} conserved_regions={n_cregions} "
        f"contrast_rows={n_contrasts} -> {out.name}",
    )


if __name__ == "__main__":
    main()
