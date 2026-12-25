#!/usr/bin/env python
"""Download every manifest entry into data/raw/. Skips files that already
exist at the expected size, extracts RAW.tar members, retries each URL twice.
Details go to derived/download.log; the console gets a summary block."""

import argparse
import io
import ssl
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from common import ROOT, UA, NOVERIFY_HOSTS, load_manifest, stage_line


def context_for(url):
    if any(h in url for h in NOVERIFY_HOSTS):
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        return ctx
    return None


def download_url(url, dest, size=None, post_query=None, timeout=3600, log=print):
    if dest.exists():
        if size is None or dest.stat().st_size == size:
            return "skip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    data = urllib.parse.urlencode({"query": post_query}).encode() if post_query else None
    last_err = None
    for attempt in (1, 2, 3):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout, context=context_for(url)) as r:
                with open(tmp, "wb") as f:
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk:
                            break
                        f.write(chunk)
            tmp.rename(dest)
            return "ok"
        except Exception as e:
            last_err = e
            log(f"retry {attempt} {url}: {e}")
            time.sleep(5 * attempt)
    if tmp.exists():
        tmp.unlink(missing_ok=True)
    raise RuntimeError(f"download failed: {url} ({last_err})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(ROOT / "derived" / "manifest.json"))
    ap.add_argument("--data-dir", default=str(ROOT / "data" / "raw"))
    args = ap.parse_args()
    manifest = load_manifest(args.manifest)
    data_dir = Path(args.data_dir)
    log_path = ROOT / "derived" / "download.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

    def log(msg):
        with open(log_path, "a", encoding="utf-8") as f:
            f.write(msg + "\n")

    t0 = time.time()
    results = {"ok": 0, "skip": 0, "fail": 0}
    failures = []
    downloaded_bytes = 0
    for e in manifest["entries"]:
        url = e.get("url")
        rid = e["id"]
        if not url:
            log(f"SKIP (pending) {rid}")
            continue
        dest_dir = data_dir / str(e["dataset"] or "misc")
        if e.get("member"):
            # peaks inside a RAW.tar
            tar_path = dest_dir / url.rsplit("/", 1)[-1]
            member_dest = dest_dir / e["member"]
            try:
                st = download_url(url, tar_path, size=None, log=log)
                results[st] += 1
                if not member_dest.exists():
                    with tarfile.open(tar_path, "r") as tf:
                        f = tf.extractfile(e["member"])
                        if f is None:
                            raise RuntimeError(f"member {e['member']} not in tar")
                        member_dest.write_bytes(f.read())
                downloaded_bytes += member_dest.stat().st_size
                log(f"OK {rid} tar+member {e['member']}")
            except Exception as ex:
                results["fail"] += 1
                failures.append((rid, str(ex)))
                log(f"FAIL {rid}: {ex}")
            continue
        dest = dest_dir / str(e.get("filename") or url.rsplit("/", 1)[-1])
        try:
            st = download_url(url, dest, size=e.get("size"), post_query=e.get("post_query"), log=log)
            results[st] += 1
            downloaded_bytes += dest.stat().st_size
            log(f"{st.upper()} {rid} -> {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
        except Exception as ex:
            results["fail"] += 1
            failures.append((rid, str(ex)))
            log(f"FAIL {rid}: {ex}")

    dt = time.time() - t0
    stage_line(
        "download",
        f"{results['ok']} ok, {results['skip']} skipped, {results['fail']} failed, "
        f"{downloaded_bytes / 1e6:.0f} MB on disk, {dt / 60:.1f} min",
    )
    for rid, err in failures:
        print(f"    FAIL {rid}: {err[:120]}")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
