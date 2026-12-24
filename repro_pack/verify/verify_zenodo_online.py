#!/usr/bin/env python3
"""Optional online check: compare the local mirror with the live Zenodo v1.6.0 record.

    python3 verify/verify_zenodo_online.py        (needs internet; not part of verify_all.sh)

Fetches https://zenodo.org/api/records/25607159, and for every file of the record checks
that data/zenodo_v160/<key> exists locally with the same md5 and size.  Exit 0 iff all match.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

API = "https://zenodo.org/api/records/25607159"


def md5_file(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=str(here / "data" / "zenodo_v160"))
    args = ap.parse_args()
    data = Path(args.data_dir)

    with urllib.request.urlopen(API, timeout=60) as r:
        rec = json.loads(r.read().decode())
    files = rec.get("files", [])
    md = rec["metadata"]
    print("record :", rec.get("doi"), "|", md.get("version"), "|", rec.get("status"),
          "|", len(files), "files")
    print("title  :", md.get("title"))

    ok = bad = 0
    for f in files:
        key = f["key"]
        want_md5 = f["checksum"].split(":")[-1]
        p = data / key
        if p.exists() and md5_file(p) == want_md5 and p.stat().st_size == f.get("size"):
            ok += 1
        else:
            bad += 1
            print("  MISMATCH", key)
    print(f"local mirror vs live Zenodo record: {ok}/{ok + bad} files identical (md5 + size)")
    return 0 if bad == 0 and ok > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
