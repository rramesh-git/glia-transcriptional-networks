"""Re-compact the two regenerated rat H3K27ac tracks at the 0.1% floor
(the 1% pass hollowed them out)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import compact_sigbin as cs  # noqa: E402

cs.FRAC = 0.001
TARGETS = {"rat_sc__H3K27ac__sham__signal", "rat_sc__H3K27ac__injury__signal"}

manifest_path = os.path.join(ROOT, "derived", "browser_tracks.json")
manifest = json.load(open(manifest_path, encoding="utf-8"))
for t in manifest.get("signal_tracks", []):
    if t.get("id") not in TARGETS:
        continue
    path = os.path.join(ROOT, t["path"])
    if not os.path.exists(path):
        print(f"{t['id']}: missing {path}", flush=True)
        continue
    before = os.path.getsize(path)
    total, floor, vmax, nchrom = cs.compact(path)
    after = os.path.getsize(path)
    t["n_runs"] = total
    t["note"] = f"noise floor {floor:.2f} (0.1% of max {vmax:.1f}); {cs.GRID}bp grid"
    print(f"{t['id']}: {before / 1e6:.0f}MB -> {after / 1e6:.0f}MB ({total} runs, floor {floor:.2f})", flush=True)

if os.path.exists(manifest_path):
    current = json.load(open(manifest_path, encoding="utf-8"))
    current.setdefault("signal_tracks", [])
    by_id = {t["id"]: t for t in manifest["signal_tracks"]}
    for t in current["signal_tracks"]:
        if t["id"] in by_id:
            t.update(by_id[t["id"]])
    manifest = current
json.dump(manifest, open(manifest_path, "w", encoding="utf-8"), indent=1)
print("manifest updated")
