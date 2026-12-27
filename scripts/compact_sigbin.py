"""Compact the rat sigbin signal tracks: drop runs below a noise floor
(0.1% of track max), quantize to a 25bp grid, and rewrite in place.
"""
import io
import json
import os
import struct
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIG = os.path.join(ROOT, "derived", "signal")
GRID = 25
FRAC = 0.01  # second pass: 1% floor for the peaky H3K27ac tracks


def read_sigbin(path):
    with open(path, "rb") as f:
        d = f.read()
    if struct.unpack_from("<I", d, 0)[0] != 0x53494742:
        raise ValueError("bad magic")
    n_chroms = struct.unpack_from("<I", d, 8)[0]
    off = 12
    # the chrom table is contiguous; run blobs follow it in the same order
    table = []
    for _ in range(n_chroms):
        if off >= len(d):
            raise ValueError("truncated chrom table")
        nlen = d[off]
        off += 1
        name = d[off:off + nlen].decode("utf-8")
        off += nlen
        n_runs = struct.unpack_from("<I", d, off)[0]
        off += 4
        table.append((name, n_runs))
    chroms = []
    for name, n_runs in table:
        chroms.append((name, off, n_runs))
        off += n_runs * 12
    return d, chroms


def compact(path):
    d, chroms = read_sigbin(path)
    vmax = 0.0
    for _, off, n in chroms:
        for i in range(n):
            v = struct.unpack_from("<f", d, off + i * 12 + 8)[0]
            vmax = max(vmax, v)
    floor = max(1.0, vmax * FRAC)
    runs_by_chrom = {}
    total = 0
    for name, off, n in chroms:
        cells = {}
        for i in range(n):
            s, e, v = struct.unpack_from("<IIf", d, off + i * 12)
            if v < floor:
                continue
            c0, c1 = s // GRID, (e - 1) // GRID
            if c1 - c0 < 8:
                for c in range(c0, c1 + 1):
                    if v > cells.get(c, 0.0):
                        cells[c] = v
            else:
                step = max(1, (c1 - c0) // 2000)
                for c in range(c0, c1 + 1, step):
                    if v > cells.get(c, 0.0):
                        cells[c] = v
        runs = [(c * GRID, c * GRID + GRID, cells[c]) for c in sorted(cells)]
        if runs:
            runs_by_chrom[name] = runs
            total += len(runs)
    with open(path, "wb") as f:
        f.write(struct.pack("<III", 0x53494742, 1, len(runs_by_chrom)))
        for name, runs in runs_by_chrom.items():
            b = name.encode("utf-8")
            f.write(struct.pack("<B", len(b)))
            f.write(b)
            f.write(struct.pack("<I", len(runs)))
        for name, runs in runs_by_chrom.items():
            for s, e, v in runs:
                f.write(struct.pack("<IIf", s, e, v))
    return total, floor, vmax, len(runs_by_chrom)


def main():
    manifest_path = os.path.join(ROOT, "derived", "browser_tracks.json")
    manifest = json.load(open(manifest_path, encoding="utf-8"))
    for t in manifest.get("signal_tracks", []):
        if t.get("format") != "sigbin" or t.get("organism") != "rat" or t.get("mark") != "H3K27ac":
            continue
        path = os.path.join(ROOT, t["path"])
        if not os.path.exists(path):
            continue
        try:
            before = os.path.getsize(path)
            total, floor, vmax, nchrom = compact(path)
            after = os.path.getsize(path)
        except Exception as exc:  # noqa: BLE001 - keep compacting the rest
            print(f"{t['id']}: FAILED ({exc})", flush=True)
            continue
        t["n_runs"] = total
        t["note"] = f"noise floor {floor:.2f} ({FRAC:.0%} of max {vmax:.1f}); {GRID}bp grid"
        print(f"{t['id']}: {before / 1e6:.0f}MB -> {after / 1e6:.0f}MB ({total} runs, floor {floor:.2f})", flush=True)
    # re-read before writing: the human pipeline may have appended entries meanwhile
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


if __name__ == "__main__":
    main()
