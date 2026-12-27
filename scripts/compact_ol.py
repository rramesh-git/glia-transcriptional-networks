"""Re-compact the rat_ol iOL H3K27me3 track with a scale-appropriate floor.

The wig-scale values are small (vmax ~80 but typical signal 0.1-5), so the
generic max(1.0, ...) floor hollowed the track. Floor here: 0.1 absolute.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import compact_sigbin as cs  # noqa: E402

TARGET = "rat_ol__H3K27me3__iOL__signal"
FLOOR = 0.1

manifest_path = os.path.join(ROOT, "derived", "browser_tracks.json")
manifest = json.load(open(manifest_path, encoding="utf-8"))
for t in manifest.get("signal_tracks", []):
    if t.get("id") != TARGET:
        continue
    path = os.path.join(ROOT, t["path"])
    d, chroms = cs.read_sigbin(path)
    cells = {}
    vmax = 0.0
    for name, off, n in chroms:
        dd = cells.setdefault(name, {})
        for i in range(n):
            import struct
            s, e, v = struct.unpack_from("<IIf", d, off + i * 12)
            if v < FLOOR:
                continue
            c0, c1 = s // cs.GRID, (e - 1) // cs.GRID
            if c1 - c0 < 8:
                for c in range(c0, c1 + 1):
                    if v > dd.get(c, 0.0):
                        dd[c] = v
            else:
                step = max(1, (c1 - c0) // 2000)
                for c in range(c0, c1 + 1, step):
                    if v > dd.get(c, 0.0):
                        dd[c] = v
    runs_by_chrom = {}
    total = 0
    for name, dd in cells.items():
        runs = [(c * cs.GRID, c * cs.GRID + cs.GRID, dd[c]) for c in sorted(dd)]
        if runs:
            runs_by_chrom[name] = runs
            total += len(runs)
            vmax = max(vmax, max(dd.values()))
    before = os.path.getsize(path)
    cs.write_sigbin.write if False else None
    # write via the same binary writer as build_browser_tracks
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    from build_browser_tracks import write_sigbin
    write_sigbin(path, runs_by_chrom)
    after = os.path.getsize(path)
    t["n_runs"] = total
    t["note"] = f"noise floor {FLOOR} (wig scale); {cs.GRID}bp grid"
    print(f"{TARGET}: {before / 1e6:.0f}MB -> {after / 1e6:.0f}MB ({total} runs, vmax {vmax:.2f})", flush=True)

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
