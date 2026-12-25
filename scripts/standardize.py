#!/usr/bin/env python
"""Standardize downloaded peak files into uniform BED6 under derived/peaks/
and record per-track stats (records, chroms, median length, parser used) in
derived/manifest_tracks.json. Signal tracks are checked for readability.

Peak input formats handled: BED/narrowPeak (direct), HOMER findPeaks text
(chr-start-end first column), and RAW.tar-extracted BEDs. Chromosome names
are normalized to UCSC style (chr prefix, chrM)."""

import argparse
import gzip
import re
import statistics
from pathlib import Path

from common import ROOT, load_manifest, save_json, stage_line


def norm_chrom(c):
    c = str(c).strip()
    low = c.lower()
    if low in ("mt", "chrm", "chrmt", "m", "mito", "chrmito"):
        return "chrM"
    if low.startswith("chr"):
        return "chr" + c[3:]
    return "chr" + c


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def parse_bed(path):
    recs = []
    with open_text(path) as f:
        for line in f:
            t = line.strip()
            if not t or t.startswith(("#", "track", "browser")):
                continue
            cols = t.split("\t")
            if len(cols) < 3:
                cols = t.split()
            if len(cols) < 3:
                continue
            try:
                start, end = int(cols[1]), int(cols[2])
            except ValueError:
                continue
            if end <= start:
                continue
            name = cols[3] if len(cols) > 3 else ""
            try:
                score = float(cols[4]) if len(cols) > 4 else 0.0
            except ValueError:
                score = 0.0
            strand = (cols[5] if len(cols) > 5 and cols[5] else ".")[0]
            recs.append((norm_chrom(cols[0]), start, end, name, score, strand))
    return recs, "bed"


def parse_homer(path):
    """HOMER findPeaks text. The column header line itself starts with '#'
    (e.g. '#PeakID\\tchr\\tstart\\tend\\tstrand\\t...'), so columns are mapped
    from that header; older compound 'chr-start-end' first columns are kept
    as a fallback."""
    recs = _parse_homer_columns(path)
    if recs:
        return recs, "homer_txt"
    recs = _parse_homer_compound(path)
    return recs, "homer_compound"


def _parse_homer_columns(path):
    recs = []
    colmap = None
    with open_text(path) as f:
        for line in f:
            t = line.rstrip("\n")
            if not t:
                continue
            if t.startswith("#"):
                body = t[1:]
                fields = [h.strip().lower() for h in body.split("\t")]
                if fields and (fields[0].startswith("peakid") or ("chr" in fields and "start" in fields)):
                    colmap = {}
                    for i, h in enumerate(fields):
                        if h == "chr":
                            colmap["chr"] = i
                        elif h == "start":
                            colmap["start"] = i
                        elif h == "end":
                            colmap["end"] = i
                        elif h == "strand":
                            colmap["strand"] = i
                        elif h == "peakid":
                            colmap["name"] = i
                        elif h == "findpeaks score":
                            colmap["score"] = i
                        elif h == "fold change vs control":
                            colmap.setdefault("score2", i)
                        elif h == "normalized tag count":
                            colmap.setdefault("tags", i)
                continue
            if colmap is None or "chr" not in colmap:
                continue
            cols = t.split("\t")
            try:
                chrom = cols[colmap["chr"]]
                start = int(cols[colmap["start"]])
                end = int(cols[colmap["end"]])
            except (KeyError, IndexError, ValueError):
                continue
            if end <= start:
                continue
            name = ""
            if colmap.get("name") is not None and colmap["name"] < len(cols):
                name = cols[colmap["name"]]
            strand = "."
            if colmap.get("strand") is not None and colmap["strand"] < len(cols):
                strand = cols[colmap["strand"]] or "."
            if strand not in ("+", "-"):
                strand = "."
            score = 0.0
            for key in ("score", "score2", "tags"):
                idx = colmap.get(key)
                if idx is not None and idx < len(cols):
                    try:
                        score = float(cols[idx])
                        break
                    except ValueError:
                        pass
            recs.append((norm_chrom(chrom), start, end, name, score, strand))
    return recs


def _parse_homer_compound(path):
    recs = []
    fold_idx = None
    header_seen = False
    with open_text(path) as f:
        for line in f:
            t = line.strip()
            if not t or t.startswith("#"):
                continue
            cols = t.split("\t")
            if cols and cols[0] and not re.match(r"^[A-Za-z0-9_.:]*-\d+-\d+$", cols[0]):
                if not header_seen:
                    header_seen = True
                    for i, h in enumerate(cols):
                        if "fold change" in h.lower():
                            fold_idx = i
                    continue
                continue
            if len(cols) < 3:
                continue
            m = re.match(r"^(.+)-(\d+)-(\d+)$", cols[0])
            if not m:
                continue
            chrom, start, end = norm_chrom(m.group(1)), int(m.group(2)), int(m.group(3))
            if end <= start:
                continue
            score = 0.0
            if fold_idx is not None and fold_idx < len(cols):
                try:
                    score = float(cols[fold_idx])
                except ValueError:
                    pass
            recs.append((chrom, start, end, "", score, "."))
    return recs


def parse_peaks(path):
    recs, parser = parse_bed(path)
    if recs:
        return recs, parser
    recs, parser = parse_homer(path)
    if recs:
        return recs, parser
    return [], "none"


def peek(path, n=3):
    try:
        with open_text(path) as f:
            return [next(f).rstrip()[:120] for _ in range(n)]
    except Exception as e:
        return [f"<unreadable: {e}>"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "derived" / "manifest.json"))
    ap.add_argument("--data-dir", default=str(ROOT / "data" / "raw"))
    ap.add_argument("--out", default=str(ROOT / "derived" / "manifest_tracks.json"))
    args = ap.parse_args()
    manifest = load_manifest(args.manifest)
    data_dir = Path(args.data_dir)
    out_dir = ROOT / "derived" / "peaks"
    out_dir.mkdir(parents=True, exist_ok=True)

    tracks = []
    failures = []
    for e in manifest["entries"]:
        rid = e["id"]
        src = data_dir / str(e["dataset"] or "misc") / str(e["filename"])
        if not src.exists():
            failures.append((rid, f"missing file {src}"))
            continue
        if e["kind"] == "peaks":
            recs, parser = parse_peaks(src)
            if not recs:
                failures.append((rid, f"unparsed; head: {' / '.join(peek(src))}"))
                continue
            recs.sort(key=lambda r: (r[0], r[1], r[2]))
            lens = [r[2] - r[1] for r in recs]
            out_path = out_dir / f"{rid}.bed"
            with open(out_path, "w", encoding="utf-8") as f:
                for chrom, start, end, name, score, strand in recs:
                    fname = name or f"{chrom}_{start}"
                    f.write(f"{chrom}\t{start}\t{end}\t{fname}\t{score:g}\t{strand}\n")
            tracks.append({
                "id": rid, "dataset": e["dataset"], "mark": e["mark"],
                "condition": e["condition"], "kind": "peaks", "parser": parser,
                "path": str(out_path.relative_to(ROOT)),
                "source_build": e.get("source_build"),
                "n_records": len(recs),
                "n_chroms": len({r[0] for r in recs}),
                "median_len": int(statistics.median(lens)),
                "series": e.get("series"),
            })
            stage_line("standardize", f"{rid}: {len(recs)} peaks ({parser}) -> {out_path.name}")
        elif e["kind"] == "signal":
            head = peek(src, 1)
            tracks.append({
                "id": rid, "dataset": e["dataset"], "mark": e["mark"],
                "condition": e["condition"], "kind": "signal", "format": e.get("format"),
                "path": str(src.relative_to(ROOT)),
                "source_build": e.get("source_build"),
                "head": head[0][:100] if head else "",
                "series": e.get("series"),
            })
        elif e["kind"] in ("counts_table", "chain", "annotation", "orthologs"):
            tracks.append({
                "id": rid, "dataset": e["dataset"], "kind": e["kind"],
                "path": str(src.relative_to(ROOT)), "series": e.get("series"),
            })

    save_json(args.out, {"tracks": tracks})
    ok_peaks = [t for t in tracks if t["kind"] == "peaks"]
    stage_line(
        "standardize",
        f"{len(ok_peaks)} peak tracks standardized, {len(tracks)} tracks recorded, "
        f"{len(failures)} failures -> {args.out}",
    )
    for rid, err in failures:
        print(f"    FAIL {rid}: {err[:160]}")


if __name__ == "__main__":
    main()
