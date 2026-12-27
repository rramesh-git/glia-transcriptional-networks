"""Resolve our downloaded human_tn bigWigs by querying each FILE accession for
its parent experiment, then joining with the manifest's ENCSR->mark/donor map."""
import glob
import json
import os
import ssl
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

TRACKS = json.load(open(os.path.join(ROOT, "derived", "manifest_tracks.json"), encoding="utf-8"))
ENCSR = {}
for t in TRACKS["tracks"]:
    if t["dataset"] == "human_tn" and t.get("kind") == "signal":
        series = t.get("series", "")
        if series.startswith("ENCODE:"):
            ENCSR[series.split(":", 1)[1]] = (t.get("mark", ""), t.get("condition", ""))

local = sorted(os.path.basename(p) for p in glob.glob(os.path.join(ROOT, "data", "raw", "human_tn", "*.bigWig")))
out = []
for name in local:
    acc = name.split(".")[0]
    url = f"https://encodeproject.org/files/{acc}/?format=json"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "explorer-build/1.0"})
    with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
        d = json.load(r)
    ds = d.get("dataset", "")
    exp = ds.rstrip("/").split("/")[-1] if ds else ""
    otype = d.get("output_type", "")
    assembly = d.get("assembly", "")
    mark, donor = ENCSR.get(exp, ("", ""))
    out.append({"mark": mark, "donor": donor, "encsr": exp, "bigwig": name,
                "output_type": otype, "assembly": assembly})
    print(f"{name}: {exp} {mark} {donor} ({otype}, {assembly})")

json.dump(out, open(os.path.join(ROOT, "derived", "human_tn_filemap.json"), "w", encoding="utf-8"), indent=1)
print(f"mapped {sum(1 for x in out if x['mark'])} of {len(out)} files")
