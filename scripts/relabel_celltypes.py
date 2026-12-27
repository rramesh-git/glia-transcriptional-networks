"""Relabel browser signal-track cell types per the 2026-12-26 narrowing:
Schwann cells (sciatic nerve) + mature oligodendrocytes (+ human tibial nerve).
The iOL H3K27me3 signal track drops out of the catalog (immature OL is not in
the current two cell types; mOL has no continuous signal yet)."""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
path = os.path.join(ROOT, "derived", "browser_tracks.json")
manifest = json.load(open(path, encoding="utf-8"))

keep = []
for t in manifest.get("signal_tracks", []):
    if t["organism"] == "rat" and t["id"].startswith("rat_sc__"):
        t["cell_type"] = "Schwann cells (sciatic nerve)"
        keep.append(t)
    elif t["organism"] == "human":
        t["cell_type"] = "Schwann cells (tibial nerve)"
        keep.append(t)
    else:
        print("dropping:", t["id"])
manifest["signal_tracks"] = keep
manifest["cell_types"] = {
    "rat": ["Schwann cells (sciatic nerve)", "mature oligodendrocytes"],
    "human": ["Schwann cells (tibial nerve)"],
}
json.dump(manifest, open(path, "w", encoding="utf-8"), indent=1)
print(f"kept {len(keep)} signal tracks; cell_types map added")
