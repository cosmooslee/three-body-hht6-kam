#!/usr/bin/env python3
"""Stage-by-stage A/B benchmark of the original HHT6 engine and the fast engine.

Both engines run the identical row-1 pipeline

    plan -> build -> verify -> check_events -> finish -> verify_twist

from their own directory, with the same worker count, back to back, so the
numbers are directly comparable.  Nothing is estimated: every value written to
bench/results.json is a wall-clock measurement of a subprocess.

usage: python bench/run_bench.py [--workers 2] [--row 1]
"""

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "_baseline_ref"      # pristine copy of astra_delivery/HHT6
FAST = ROOT

STAGES = [
    ("plan", ["plan.py", "{row}"]),
    ("build", ["build.py", "{row}", "{workers}"]),
    ("verify", ["verify.py", "{row}"]),
    ("check_events", ["check_events.py", "{row}"]),
    ("finish", ["finish.py", "{row}"]),
    ("verify_twist", ["verify_twist.py", "{row}"]),
]


def run_stage(cwd, name, cmd, row, workers):
    argv = [sys.executable] + [c.format(row=row, workers=workers) for c in cmd]
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    t0 = time.perf_counter()
    r = subprocess.run(argv, cwd=str(cwd), capture_output=True, text=True, env=env)
    dt = time.perf_counter() - t0
    tail = (r.stdout or r.stderr).strip().splitlines()
    return {
        "stage": name,
        "seconds": round(dt, 3),
        "rc": r.returncode,
        "last_line": tail[-1][:200] if tail else "",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--row", default="1")
    ap.add_argument("--out", default=str(ROOT / "bench" / "results.json"))
    args = ap.parse_args()

    out = {"row": args.row, "workers": args.workers, "stages": {}}
    for tag, cwd in (("original", BASELINE), ("fast", FAST)):
        rows = []
        for name, cmd in STAGES:
            res = run_stage(cwd, name, cmd, args.row, args.workers)
            print(f"{tag:9s} {name:14s} {res['seconds']:8.3f}s  rc={res['rc']}")
            rows.append(res)
        out["stages"][tag] = rows
    tot = {t: round(sum(s["seconds"] for s in out["stages"][t]), 3)
           for t in out["stages"]}
    out["total"] = tot
    out["speedup"] = {o["stage"]: (round(o["seconds"] / f["seconds"], 2)
                                   if f["seconds"] else None)
                      for o, f in zip(out["stages"]["original"], out["stages"]["fast"])}
    out["total_speedup"] = round(tot["original"] / tot["fast"], 2)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({"total": tot, "total_speedup": out["total_speedup"]}, indent=1))
    return 0 if all(s["rc"] == 0 for t in out["stages"].values() for s in t) else 1


if __name__ == "__main__":
    sys.exit(main())
