"""Derive the mature-OL-specific human enhancer track: H3K27ac peaks GAINED
in mature oligodendrocytes vs OPCs (GSE239660, hg38).

Joins the maturation contrast (call == 'gained', keyed by region_id) with the
consensus peak BED (name column = region_id), keeping the consensus scores.
Registers the track in manifest_tracks.json (merge-safe).
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

contrast = os.path.join(ROOT, "derived", "contrasts", "human_ol_maturation__H3K27ac.tsv")
bed_in = os.path.join(ROOT, "derived", "peaks", "human_ol__H3K27ac__consensus__peaks.bed")
bed_out = os.path.join(ROOT, "derived", "peaks", "human_ol__H3K27ac__MO_gained__peaks.bed")

gained = set()
with open(contrast, encoding="utf-8") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    i_id = header.index("region_id")
    i_call = header.index("call")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) > i_call and p[i_call] == "gained":
            gained.add(p[i_id])
print(f"contrast: {len(gained)} gained regions")

kept = 0
with open(bed_in, encoding="utf-8") as fin, open(bed_out, "w", newline="\n") as fout:
    for line in fin:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 4 and p[3] in gained:
            fout.write("\t".join(p) + "\n")
            kept += 1
print(f"bed: kept {kept} MO-gained peaks -> {os.path.basename(bed_out)}")

manifest_path = os.path.join(ROOT, "derived", "manifest_tracks.json")
manifest = json.load(open(manifest_path, encoding="utf-8"))
entry = {
    "id": "human_ol__H3K27ac__MO_gained__peaks",
    "dataset": "human_ol",
    "mark": "H3K27ac",
    "condition": "MO_gained",
    "kind": "peaks",
    "path": "derived/peaks/human_ol__H3K27ac__MO_gained__peaks.bed",
    "series": "GSE239660",
    "note": "H3K27ac peaks gained in mature oligodendrocytes vs OPC (maturation contrast, q-filtered); consensus scores retained; hg38",
}
manifest["tracks"] = [t for t in manifest["tracks"] if t["id"] != entry["id"]]
manifest["tracks"].append(entry)
json.dump(manifest, open(manifest_path, "w", encoding="utf-8"), indent=1)
print("manifest updated")
