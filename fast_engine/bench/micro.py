#!/usr/bin/env python3
"""Micro-benchmarks of the individual bottlenecks, same process, same machine.

Each measurement runs the same work twice - once through the original Python
implementation and once through the C core - by switching the fast path off and
on, so the numbers isolate one bottleneck at a time.

Run from fast_engine/:  python bench/micro.py
"""

import json
import pickle
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from flint import arb, ctx, fmpq

import kam.local as L
import kam.series as SM
from kam._pack import pack
from kam.algebra import ArbL1
from kam.series import Series
from kam.tm_cauchy import symmetric, top, _scalar, _time
from plan import load

ctx.prec = 200
ROW = "1"


def timed(fn, repeat=1):
    best = None
    for _ in range(repeat):
        t = time.perf_counter()
        fn()
        dt = time.perf_counter() - t
        best = dt if best is None else min(best, dt)
    return best


def main():
    plan = json.loads((ROOT / f"plan{ROW}.json").read_text())
    raw = plan["steps"][0]
    ex = lambda q: arb(fmpq(q))
    p = [ex(q) for q in raw[0]]
    h = ex(raw[1])
    width = ex(plan["width"])
    space = ex(plan["space"])
    X = [a + symmetric(width) for a in p]
    job = (0, raw, plan["precision"], plan["N"], plan["width"], plan["space"], 3)

    out = {}

    # 1. local solver step (kam.local.piece) -----------------------------------
    keep_local, keep_series = L._C, (SM._C, Series._fast)
    L._C = None
    SM._C = None
    t_py_piece = timed(lambda: L.piece(job), repeat=2)
    L._C, SM._C = keep_local, keep_series[0]
    t_c_piece = timed(lambda: L.piece(job), repeat=2)
    out["local step (piece)"] = (t_py_piece, t_c_piece)

    # 2. fixed(): the spatial jet recurrence ----------------------------------
    B = Series(ArbL1, plan["N"]).build(X)
    L._C = None
    t_py_fixed = timed(lambda: L.fixed(B, h, plan["N"], 3), repeat=2)
    L._C = keep_local
    t_c_fixed = timed(lambda: L.fixed(B, h, plan["N"], 3), repeat=2)
    out["fixed (spatial jet)"] = (t_py_fixed, t_c_fixed)

    # 3. Series.build: the time recurrence ------------------------------------
    N = plan["N"] + 14
    SM._C = None
    t_py_series = timed(lambda: Series(ArbL1, N).build(p), repeat=2)
    SM._C = keep_series[0]
    t_c_series = timed(lambda: Series(ArbL1, N).build(p), repeat=2)
    out["Series.build (N=%d)" % N] = (t_py_series, t_c_series)

    # 4. acb tail bound (_scalar + _time) --------------------------------------
    t_tail = timed(lambda: top(_time(_scalar(X, [space] * 6, plan["N"] + 4, True),
                                    h, h, plan["N"], plan["N"] + 4)), repeat=2)
    out["tail bound _scalar+_time (unchanged)"] = (t_tail, t_tail)

    # 5. cache serialisation ---------------------------------------------------
    jsonl = ROOT / f"_bench_cache{ROW}.jsonl"
    binp = ROOT / f"_bench_cache{ROW}.bin"
    with open(ROOT / f"_baseline_ref" / f"cache{ROW}.jsonl") as f:
        header = f.readline()
        recs = [json.loads(line) for line in f]
    with open(ROOT / f"cache{ROW}.bin", "rb") as f:
        f.read(17)
        pickle.load(f)
        recs2 = []
        while True:
            try:
                recs2.append(pickle.load(f))
            except EOFError:
                break

    def w_json():
        with open(jsonl, "w") as f:
            f.write(header)
            for r in recs:
                f.write(json.dumps(r, default=int) + "\n")

    def r_json():
        with open(jsonl) as f:
            next(f)
            return [json.loads(line) for line in f]

    def w_bin():
        with open(binp.with_suffix(".tmp"), "wb") as f:
            f.write(b"HHT6FASTCACHE1\n")
            pickle.dump({"plan_sha256": "x", "deg": 3}, f, protocol=5)
            for r in recs2:
                pickle.dump(r, f, protocol=5)

    def r_bin():
        with open(binp.with_suffix(".tmp"), "rb") as f:
            f.read(17)
            pickle.load(f)
            out = []
            while True:
                try:
                    out.append(pickle.load(f))
                except EOFError:
                    return out

    out["cache write (311 steps)"] = (timed(w_json, 2), timed(w_bin, 2))
    out["cache read  (311 steps)"] = (timed(r_json, 2), timed(r_bin, 2))
    jsonl.unlink(missing_ok=True)
    binp.with_suffix(".tmp").unlink(missing_ok=True)

    print(f"{'work item':44s} {'original':>10s} {'fast':>10s} {'speedup':>8s}")
    for k, (a, b) in out.items():
        print(f"{k:44s} {a * 1e3:9.1f}ms {b * 1e3:9.1f}ms {a / b:7.2f}x")
    (ROOT / "bench" / "micro.json").write_text(
        json.dumps({k: {"original_s": a, "fast_s": b, "speedup": a / b}
                    for k, (a, b) in out.items()}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
