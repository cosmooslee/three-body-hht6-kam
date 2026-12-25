#!/usr/bin/env python3
"""Layer 1b — provenance of the mirrored data: byte-identical to Zenodo v1.7.0.

The 56 files under data/zenodo_v170/ are the files of the published Zenodo record
    10.5281/zenodo.25618481  (https://zenodo.org/records/25618481)
with the record's flat file names.  ZENODO_FILE_MAP_v1.7.0.tsv (part of that record)
lists uploaded_name -> package_path, sha256, md5, size_bytes for the other 55 files.

This script re-checks every row (sha256, md5, size), checks that the directory contains
exactly the 56 record files, and cross-checks the package-level SHA256SUMS.txt (54 entries,
./orbits/<tag>/... paths) against the same map.

Exit code 0 iff every check passes.  Standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

MAP_NAME = "ZENODO_FILE_MAP_v1.7.0.tsv"
PKG_SUMS = "SHA256SUMS.txt"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def md5_file(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-dir", default=str(here / "data" / "zenodo_v170"))
    ap.add_argument("--out", default=str(here / "results" / "layer1_mirror_v170.json"))
    args = ap.parse_args()
    data = Path(args.data_dir)
    t0 = time.time()

    items = []

    def chk(name, ok, detail=None):
        items.append({"name": name, "ok": bool(ok), "detail": detail})

    map_p = data / MAP_NAME
    rows = []
    if map_p.exists():
        lines = map_p.read_text().splitlines()
        hdr = lines[0].split("\t")
        for line in lines[1:]:
            if not line.strip():
                continue
            cols = line.split("\t")
            rows.append(dict(zip(hdr, cols)))
    chk("map_file_present_and_55_rows", map_p.exists() and len(rows) == 55,
        {"rows": len(rows), "header": hdr if rows else None})

    files_on_disk = sorted(p.name for p in data.iterdir() if p.is_file())
    expected = sorted([r["uploaded_name"] for r in rows] + [MAP_NAME])
    chk("directory_contains_exactly_the_56_record_files", files_on_disk == expected,
        {"n_on_disk": len(files_on_disk), "n_expected": len(expected),
         "missing": sorted(set(expected) - set(files_on_disk)),
         "extra": sorted(set(files_on_disk) - set(expected))})

    for r in rows:
        p = data / r["uploaded_name"]
        ok = (p.exists() and sha256_file(p) == r["sha256"]
              and md5_file(p) == r["md5"] and p.stat().st_size == int(r["size_bytes"]))
        chk("zenodo_mirror:" + r["uploaded_name"], ok,
            {"sha256": r["sha256"][:16] + "...", "size": r["size_bytes"]})

    # package-level SHA256SUMS (61 entries with ./orbits/<tag>/... paths)
    by_pkg = {r["package_path"].lstrip("./"): r for r in rows}
    n_pkg, bad_pkg = 0, []
    sums_p = data / PKG_SUMS
    if sums_p.exists():
        for line in sums_p.read_text().splitlines():
            if not line.strip():
                continue
            h, path = line.split(None, 1)
            apath = path.strip().lstrip("./")
            r = by_pkg.get(apath)
            ok = r is not None and r["sha256"] == h
            n_pkg += 1
            if not ok:
                bad_pkg.append(apath)
            chk("package_SHA256SUMS:" + apath, ok, {"sha256": h[:16] + "..."})
    chk("package_SHA256SUMS_has_54_entries", n_pkg == 54 and not bad_pkg,
        {"entries": n_pkg, "bad": bad_pkg[:5]})

    npass = sum(1 for x in items if x["ok"])
    report = {
        "layer": "1b_zenodo_mirror",
        "record": "10.5281/zenodo.25618481",
        "url": "https://zenodo.org/records/25618481",
        "checks": len(items), "passed": npass, "failed": len(items) - npass,
        "status": "PASS" if npass == len(items) else "FAIL",
        "seconds": round(time.time() - t0, 2),
        "items": items,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print(f"[{report['status']}] Zenodo v1.7.0 mirror  {npass}/{len(items)} checks  "
          f"({report['seconds']} s)  DOI {report['record']}")
    for it in items:
        if not it["ok"]:
            print("    FAIL  " + it["name"])
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
