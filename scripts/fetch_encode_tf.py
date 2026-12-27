"""Acquire ENCODE TF ChIP-seq narrowPeak sets (hg38) for the CNN training set.

Selects one released experiment per transcription factor, preferring
replicated/IDR or pooled peaks, and downloads the BED narrowPeak file.
Caps at MAX_TF factors. Output: data/raw/encode_tf/<tf>.narrowPeak.gz +
manifest.json mapping TF -> experiment accession.
"""
import gzip
import json
import os
import time
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "data", "raw", "encode_tf")
MAX_TF = 90
HEADERS = {"Accept": "application/json"}


def jget(url):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def fetch(url, path):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=300) as r, open(path, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    manifest_path = os.path.join(OUT_DIR, "manifest.json")
    manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}

    url = (
        "https://www.encodeproject.org/search/?type=Experiment"
        "&assay_title=TF+ChIP-seq&status=released&assembly=GRCh38"
        "&files.output_type=IDR+thresholded+peaks&limit=all"
    )
    data = jget(url)
    graphs = data.get("@graph", [])
    print(f"experiments with IDR peaks: {len(graphs)}")

    per_tf = {}
    for g in graphs:
        t = g.get("target")
        tf = t.get("label") if isinstance(t, dict) else t
        if not tf or tf in manifest:
            continue
        per_tf.setdefault(tf, []).append(g["accession"])

    tfs = sorted(per_tf)
    print(f"unique TF targets: {len(tfs)}")

    got = 0
    for tf in tfs:
        if got >= MAX_TF:
            break
        acc = per_tf[tf][0]
        try:
            exp = jget(f"https://www.encodeproject.org/experiments/{acc}/")
        except Exception as e:
            print(f"  {tf}: experiment fetch failed ({e})")
            continue
        # prefer IDR thresholded peaks, fall back to pooled peaks
        files = exp.get("files", [])
        cand = [
            f for f in files
            if f.get("output_type") == "IDR thresholded peaks"
            and f.get("file_format") == "bed"
            and f.get("status") == "released"
            and f.get("assembly") == "GRCh38"
        ]
        if not cand:
            cand = [
                f for f in files
                if f.get("output_type") == "peaks"
                and f.get("file_format") == "bed"
                and f.get("status") == "released"
                and f.get("assembly") == "GRCh38"
            ]
        if not cand:
            continue
        f = cand[0]
        href = f["href"]
        url = href if href.startswith("http") else f"https://www.encodeproject.org{href}"
        path = os.path.join(OUT_DIR, f"{tf}.narrowPeak.gz")
        try:
            fetch(url, path)
        except Exception as e:
            print(f"  {tf}: download failed ({e})")
            continue
        with gzip.open(path, "rt") as fh:
            n = sum(1 for _ in fh)
        manifest[tf] = {"accession": acc, "file": os.path.basename(path), "peaks": n}
        got += 1
        print(f"  {tf} ({acc}): {n} peaks")
        if got % 10 == 0:
            json.dump(manifest, open(manifest_path, "w"), indent=1)
        time.sleep(0.3)

    json.dump(manifest, open(manifest_path, "w"), indent=1)
    print(f"done: {got} TFs -> {OUT_DIR}")


if __name__ == "__main__":
    main()
