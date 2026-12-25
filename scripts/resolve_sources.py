#!/usr/bin/env python
"""Resolve every entry in config/datasets.yaml into concrete, downloadable
URLs and write derived/manifest.json.

Network use: GEO FTP listings and filelist.txt, the ENCODE portal API,
UCSC chain URLs from config, Ensembl BioMart for orthologs. Read-only apart
from writing the manifest. Prints one compact summary block.
"""

import argparse
import fnmatch
import json
import re
import ssl
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

import yaml

from common import ROOT, UA, NOVERIFY_HOSTS, fetch, save_json, stage_line


def geo_prefix(series):
    num = series[3:]
    return "GSE" + num[:-3] + "nnn"


def geo_suppl_url(series):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_prefix(series)}/{series}/suppl/"


def geo_listing(series):
    html = fetch(geo_suppl_url(series), timeout=90)
    names = [
        n
        for n in re.findall(r'href="([^"]+)"', html)
        if n and not n.startswith(("/", "?")) and not n.endswith(".html")
    ]
    return names


def geo_filelist(series):
    """name -> size in bytes, from suppl/filelist.txt (members of RAW.tar
    included). Empty dict when the series has no filelist."""
    try:
        text = fetch(geo_suppl_url(series) + "filelist.txt", timeout=60)
    except Exception:
        return {}
    sizes = {}
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) >= 5 and parts[0] in ("File", "Archive"):
            try:
                sizes[parts[1].strip()] = int(parts[3])
            except ValueError:
                pass
    return sizes


def mark_key(mark):
    return mark.lower().replace("h3", "")


def condition_keys(condition):
    if not condition:
        return ("",)
    if condition.startswith("injury"):
        return ("injury", "cut")
    if condition.startswith("sham"):
        return ("sham",)
    return (condition.lower(),)


def loose_match(names, mark, condition, exts):
    """Fallback when the config glob misses: mark + condition keyword, loose."""
    mk, cks = mark_key(mark), condition_keys(condition)
    out = []
    for n in names:
        nl = n.lower()
        if not any(nl.endswith(e) for e in exts):
            continue
        if mk not in nl:
            continue
        if not any(k in nl for k in cks):
            continue
        out.append(n)
    return out


def ext_format(name):
    nl = name.lower()
    if "bedgraph" in nl:
        return "bedgraph"
    if nl.endswith(".wig.gz") or nl.endswith(".wig"):
        return "wig"
    if "narrowpeak" in nl or "broadpeak" in nl:
        return "narrowpeak"
    if nl.endswith(".bed.gz") or nl.endswith(".bed"):
        return "bed"
    if nl.endswith(".txt.gz") or nl.endswith(".txt"):
        return "homer_txt"
    if nl.endswith(".bw"):
        return "bigwig"
    if nl.endswith(".xlsx"):
        return "xlsx"
    return "unknown"


def head_ok(url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers=UA)
        ctx = None
        if any(h in url for h in NOVERIFY_HOSTS):
            ctx = ssl.create_default_context()
            ctx.check_hostname = False
            ctx.verify_mode = ssl.CERT_NONE
        with urllib.request.urlopen(req, timeout=30, context=ctx) as r:
            return r.status == 200
    except Exception:
        return False


def entry(**kw):
    base = {
        "dataset": None, "mark": None, "condition": None, "kind": None,
        "format": None, "url": None, "filename": None, "size": None,
        "source_build": None, "series": None, "gsm": None, "member": None,
        "notes": "",
    }
    base.update(kw)
    return base


def resolve_rat_geo(cfg, ds_key, entries):
    ds = cfg["datasets"][ds_key]
    for mark, track_list in ds["tracks"].items():
        for t in track_list:
            series = t["series"]
            names = geo_listing(series)
            sizes = geo_filelist(series)
            handled_gsm_tar = False
            for kind, key in (("peaks", "peaks_glob"), ("signal", "signal_glob")):
                pat = t.get(key)
                if pat:
                    cands = [n for n in names if fnmatch.fnmatch(n, pat)]
                    if not cands:
                        if kind == "peaks":
                            cands = loose_match(
                                names, mark, t.get("condition", ""),
                                (".bed.gz", ".bed", ".txt.gz", ".txt"),
                            )
                        else:
                            cands = loose_match(
                                names, mark, t.get("condition", ""),
                                (".bedgraph.gz", ".bedgraph", ".wig.gz", ".wig"),
                            )
                    if not cands and kind == "signal":
                        # signals may exist only inside RAW.tar (filelist members)
                        cands = [k for k in sizes if fnmatch.fnmatch(k, pat)]
                        if cands:
                            cands.sort(key=lambda n: -sizes.get(n, 0))
                            pick = cands[0]
                            entries.append(
                                entry(
                                    id=f"{ds['id']}__{mark}__{t.get('condition', '')}__{kind}",
                                    dataset=ds["id"], mark=mark, condition=t.get("condition", ""),
                                    kind=kind, format=ext_format(pick),
                                    url=geo_suppl_url(series) + f"{series}_RAW.tar",
                                    filename=pick, size=sizes.get(pick),
                                    source_build=ds["source_build"], series=series,
                                    member=pick, notes="extract from RAW.tar",
                                )
                            )
                            continue
                    if not cands:
                        stage_line(
                            "resolve",
                            f"WARN no {kind} match: {series} {mark} {t.get('condition')} glob={pat}",
                        )
                        continue
                    # prefer raw peaks (non-DB files), then the largest
                    cands.sort(key=lambda n: ("DB" in n, -sizes.get(n, 0)))
                    pick = cands[0]
                    entries.append(
                        entry(
                            id=f"{ds['id']}__{mark}__{t.get('condition', '')}__{kind}",
                            dataset=ds["id"], mark=mark, condition=t.get("condition", ""),
                            kind=kind, format=ext_format(pick),
                            url=geo_suppl_url(series) + pick, filename=pick,
                            size=sizes.get(pick), source_build=ds["source_build"],
                            series=series,
                            notes=t.get("condition_detail", ""),
                        )
                    )
                elif kind == "peaks" and t.get("gsm") and not t.get("signal_glob"):
                    # GSE42454-style: per-GSM peaks live inside RAW.tar
                    members = [
                        k for k in sizes
                        if k.startswith(t["gsm"] + "_") and k.endswith(".bed.gz")
                    ]
                    if not members:
                        stage_line("resolve", f"WARN no tar member for {t['gsm']} in {series}")
                        continue
                    member = members[0]
                    entries.append(
                        entry(
                            id=f"{ds['id']}__{mark}__{t['condition']}__peaks",
                            dataset=ds["id"], mark=mark, condition=t["condition"],
                            kind="peaks", format="bed",
                            url=geo_suppl_url(series) + f"{series}_RAW.tar",
                            filename=member, size=sizes.get(member),
                            source_build=ds["source_build"], series=series,
                            gsm=t["gsm"], member=member,
                            notes="extract from RAW.tar",
                        )
                    )
                    handled_gsm_tar = True
            _ = handled_gsm_tar


def resolve_encode_tibial(cfg, entries):
    marks = set(cfg["marks"])
    url = "https://www.encodeproject.org/search/?" + urllib.parse.urlencode(
        {
            "type": "Experiment",
            "assay_title": "Histone ChIP-seq",
            "status": "released",
            "limit": "all",
            "format": "json",
        }
    )
    req = urllib.request.Request(
        url, headers={"Accept": "application/json", "User-Agent": UA["User-Agent"]}
    )
    with urllib.request.urlopen(req, timeout=240) as r:
        data = json.load(r)
    hits = [
        g
        for g in data.get("@graph", [])
        if "tibial nerve" in str(g.get("biosample_summary", "")).lower()
        and isinstance(g.get("target"), dict)
        and str(g["target"].get("label", "")) in marks
    ]
    stage_line("resolve", f"ENCODE tibial nerve histone experiments for our marks: {len(hits)}")
    for g in hits:
        acc = g["accession"]
        label = g["target"]["label"]
        summ = str(g.get("biosample_summary", ""))
        m = re.search(r"(male|female)\s+\w+\s+\((\d+)", summ)
        cond = f"{m.group(1)[0].upper()}{m.group(2)}" if m else f"donor{acc[-3:]}"
        try:
            req = urllib.request.Request(
                f"https://www.encodeproject.org/experiments/{acc}/?format=json",
                headers={"Accept": "application/json", "User-Agent": UA["User-Agent"]},
            )
            with urllib.request.urlopen(req, timeout=60) as r:
                ej = json.load(r)
        except Exception as e:
            stage_line("resolve", f"WARN ENCODE {acc}: {e}")
            continue

        def pick(output_type, fmt):
            cands = [
                f
                for f in ej.get("files", [])
                if f.get("status") == "released"
                and f.get("output_type") == output_type
                and f.get("file_format") == fmt
            ]
            cands.sort(
                key=lambda f: (
                    f.get("replicate") is not None,
                    "idr" not in str(f.get("title", "")).lower(),
                    -int(f.get("file_size") or 0),
                )
            )
            return cands[0] if cands else None

        for kind, ot, fmt in (
            ("peaks", "peaks", "bed"),
            ("signal", "fold change over control", "bigWig"),
        ):
            f = pick(ot, fmt)
            if not f:
                continue
            entries.append(
                entry(
                    id=f"human_tn__{label}__{cond}__{kind}",
                    dataset="human_tn", mark=label, condition=cond, kind=kind,
                    format="narrowpeak" if kind == "peaks" else "bigwig",
                    url="https://www.encodeproject.org" + f["href"],
                    filename=f["href"].rsplit("/", 1)[-1],
                    size=f.get("file_size"), source_build="hg38",
                    series=f"ENCODE:{acc}", notes=summ,
                )
            )


def resolve_human_ol(cfg, entries):
    series = "GSE239660"
    sel = cfg["datasets"]["human_oligodendrocyte_lineage"]["sample_selection"]
    max_per = int(sel.get("max_per_type", 4))
    names = geo_listing(series)
    filelist = geo_filelist(series)
    per_type = {}
    for n in filelist:
        m = re.match(r"(GSM\d+)_Subject_(\d+)-(MO|OPC)\.1M\.bw$", n)
        if m:
            per_type.setdefault(m.group(3), []).append((int(m.group(2)), n, m.group(1)))
    for ctype, lst in sorted(per_type.items()):
        lst.sort()
        for subj, n, gsm in lst[:max_per]:
            sample_url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:6]}nnn/{gsm}/suppl/{n}"
            if head_ok(sample_url):
                url, member = sample_url, None
            else:
                url = geo_suppl_url(series) + f"{series}_RAW.tar"
                member = n
            entries.append(
                entry(
                    id=f"human_ol__H3K27ac__{ctype}_s{subj}__signal",
                    dataset="human_ol", mark="H3K27ac", condition=f"{ctype}_s{subj}",
                    kind="signal", format="bigwig", url=url, filename=n,
                    size=filelist.get(n), source_build="hg38", series=series,
                    gsm=gsm, member=member,
                    notes="adult/infant split resolved at analysis from coverage tables",
                )
            )
    for n in names:
        if n.endswith(".xlsx"):
            entries.append(
                entry(
                    id=f"human_ol__counts__{n}",
                    dataset="human_ol", mark="H3K27ac", condition=None,
                    kind="counts_table", format="xlsx",
                    url=geo_suppl_url(series) + n, filename=n, size=filelist.get(n),
                    source_build="hg38", series=series,
                    notes="consensus peak coordinates and counts (original DESeq2 input)",
                )
            )


def resolve_ref_assets(cfg, entries):
    base = cfg["genomes"]["chains"]["base_url"]
    for pair in ("rn4ToRn6", "rn5ToRn6", "rn6ToHg38", "hg38ToRn6"):
        src = pair[: pair.index("To")]
        dst = pair[pair.index("To") + 2 :]
        url = base.format(src=src, dst=dst)
        entries.append(
            entry(
                id=f"chain__{pair}", dataset="ref", kind="chain", format="chain",
                url=url, filename=f"{pair}.over.chain.gz", source_build=src,
                series="UCSC liftOver",
            )
        )
    for org in ("rat", "human"):
        g = cfg["genomes"]["gene_annotation"][org]
        entries.append(
            entry(
                id=f"gtf__{org}", dataset="ref", kind="annotation", format="gtf",
                url=g["url"], filename=g["url"].rsplit("/", 1)[-1],
                series=f"Ensembl {g['build']}",
            )
        )


def resolve_orthologs(entries):
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6">
  <Dataset name="rnorvegicus_gene_ensembl" interface="default">
    <Filter name="with_hsapiens_homolog" value="1"/>
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="hsapiens_homolog_ensembl_gene_id"/>
    <Attribute name="hsapiens_homolog_associated_gene_name"/>
  </Dataset>
</Query>"""
    for host in ("https://www.ensembl.org", "https://useast.ensembl.org"):
        try:
            data = urllib.parse.urlencode({"query": xml}).encode()
            req = urllib.request.Request(host + "/biomart/martservice", data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=240) as r:
                body = r.read().decode("utf-8", "replace")
            if not body.strip() or body.strip().startswith("<"):
                raise ValueError("non-TSV response")
            entries.append(
                entry(
                    id="orthologs__rat_human", dataset="ref", kind="orthologs",
                    format="tsv", url=host + "/biomart/martservice", post_query=xml,
                    filename="rat_human_orthologs.tsv", series="Ensembl BioMart",
                )
            )
            stage_line("resolve", f"orthologs: BioMart OK via {host}")
            return
        except Exception as e:
            stage_line("resolve", f"orthologs: {host} failed ({e})")
    entries.append(
        entry(
            id="orthologs__rat_human", dataset="ref", kind="orthologs", format="tsv",
            url=None, filename="rat_human_orthologs.tsv",
            notes="PENDING: BioMart unreachable, retry at download stage",
        )
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(ROOT / "config" / "datasets.yaml"))
    ap.add_argument("--out", default=str(ROOT / "derived" / "manifest.json"))
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config, "r", encoding="utf-8"))

    entries = []
    resolve_rat_geo(cfg, "rat_schwann_nerve", entries)
    resolve_rat_geo(cfg, "rat_oligodendrocyte_lineage", entries)
    resolve_encode_tibial(cfg, entries)
    resolve_human_ol(cfg, entries)
    resolve_ref_assets(cfg, entries)
    resolve_orthologs(entries)

    save_json(args.out, {"entries": entries})
    counts = Counter((e["dataset"], e["kind"]) for e in entries)
    stage_line("resolve", f"manifest written: {len(entries)} entries -> {args.out}")
    for (d, k), n in sorted(counts.items()):
        print(f"    {d} {k}: {n}")
    pending = [e for e in entries if not e.get("url")]
    for e in pending:
        print(f"    PENDING {e['id']}: {e.get('notes', '')}")
    total_mb = sum(e.get("size") or 0 for e in entries) / 1e6
    print(f"    known sizes total: {total_mb:.0f} MB")


if __name__ == "__main__":
    main()
