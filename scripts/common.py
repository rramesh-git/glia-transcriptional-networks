"""Shared helpers for the ingestion pipeline scripts."""

import json
import ssl
import time
import urllib.request
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
UA = {"User-Agent": "histone-modification-explorer/0.1 (github.com/rramesh-git)"}
NOVERIFY_HOSTS = ("dbarchive.biosciencedbc.jp", "hgdownload.soe.ucsc.edu")


def load_config(path=None):
    path = Path(path) if path else ROOT / "config" / "datasets.yaml"
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def fetch(url, timeout=120, binary=False):
    ctx = None
    if any(h in url for h in NOVERIFY_HOSTS):
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
        data = r.read()
    return data if binary else data.decode("utf-8", "replace")


def load_manifest(path=None):
    path = Path(path) if path else ROOT / "derived" / "manifest.json"
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def save_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1)
    return path


def stage_line(stage, msg):
    print(f"[{stage}] {msg}", flush=True)
