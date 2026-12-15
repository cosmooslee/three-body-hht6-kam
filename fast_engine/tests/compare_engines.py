#!/usr/bin/env python3
"""Equivalence of the fast engine and the untouched original engine (row 1).

Checks, in order:

1. every ball of the local-jet cache (311 steps x 498 entries): are the
   midpoints identical, how far apart can they be, how far apart are the radii,
   and is either ball contained in the other;
2. the four downstream results - the Krawczyk data in jet1.json, the spectral
   and torsion data in torsion1.json, and the independent twist file - agree;
3. the ORIGINAL verifier (astra_delivery/HHT6 copies in _baseline_ref) accepts
   the FAST engine's cache, i.e. the fast cache is a valid input to the proof
   code that was never touched.

Run from fast_engine/:  python tests/compare_engines.py
"""

import json
import shutil
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "_baseline_ref"
ROW = "1"


def norm(x):
    """JSON lists vs pickle tuples -> comparable nested tuples of ints"""
    if isinstance(x, (list, tuple)):
        return tuple(norm(v) for v in x)
    return int(x)


def val(t):
    return F(int(t[0][0])) * F(2) ** int(t[0][1])


def rad(t):
    return F(int(t[1][0])) * F(2) ** int(t[1][1])


def load_base_cache():
    rows = []
    with open(BASE / f"cache{ROW}.jsonl") as f:
        first = json.loads(next(f))
        for line in f:
            rows.append(json.loads(line))
    return first, rows


def load_fast_cache():
    import pickle
    rows = []
    with open(ROOT / f"cache{ROW}.bin", "rb") as f:
        f.read(17)
        hdr = pickle.load(f)
        while True:
            try:
                rows.append(pickle.load(f))
            except EOFError:
                break
    return hdr, rows


def compare_cache():
    first, base = load_base_cache()
    hdr, fast = load_fast_cache()
    assert len(base) == len(fast), (len(base), len(fast))
    n = exact = 0
    worst_mid = 0.0
    worst_rad = 0.0
    worst_mid_over_rad = 0.0
    base_in_fast = fast_in_base = 0
    for b, f in zip(base, fast):
        assert b[0] == f[0]
        for d in range(3):
            for x, y in zip(b[1][d], f[1][d]):
                x, y = norm(x), norm(y)
                n += 1
                vx, vy = val(x), val(y)
                rx, ry = rad(x), rad(y)
                if vx == vy:
                    exact += 1
                else:
                    worst_mid = max(worst_mid, float(abs(vx - vy) / (abs(vy) or 1)))
                worst_rad = max(worst_rad, float(abs(rx - ry) / (ry or 1)))
                if vx - rx >= vy - ry and vx + rx <= vy + ry:
                    base_in_fast += 1
                if vy - ry >= vx - rx and vy + ry <= vx + rx:
                    fast_in_base += 1
                if ry:
                    worst_mid_over_rad = max(worst_mid_over_rad,
                                             float(abs(vx - vy) / ry))
        assert norm(b[2]) == norm(f[2]), "residual jets differ"
        assert norm(b[4]) == norm(f[4]), "distance classes differ"
    print(f"cache: {n} balls over {len(base)} steps")
    print(f"  identical midpoints      : {exact}/{n} ({100.0 * exact / n:.1f}%)")
    print(f"  worst midpoint deviation : {worst_mid:.3e} (relative)")
    print(f"  worst radius deviation   : {worst_rad:.3e} (relative, mag ulp)")
    print(f"  max |midpoint difference| / radius : {worst_mid_over_rad:.3e}")
    print(f"  original ball inside fast: {base_in_fast}/{n}")
    print(f"  fast ball inside original: {fast_in_base}/{n}")
    return dict(balls=n, exact_mid=exact, worst_mid=worst_mid,
                worst_mid_over_rad=worst_mid_over_rad,
                worst_rad=worst_rad, base_in_fast=base_in_fast,
                fast_in_base=fast_in_base, steps=len(base))


def num(x):
    """rational strings -> Fraction, everything else unchanged"""
    if isinstance(x, dict):
        return {k: num(v) for k, v in x.items()}
    if isinstance(x, list):
        return [num(v) for v in x]
    if isinstance(x, str):
        try:
            return F(x)
        except (ValueError, ZeroDivisionError):
            return x
    return x


def close(a, b, rel=1e-12):
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y, rel) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], rel) for k in a)
    if isinstance(a, F) and isinstance(b, F):
        if a == b:
            return True
        return abs(a - b) <= rel * max(abs(a), abs(b), F(1, 10 ** 300))
    return a == b


def compare_json(name, keys):
    a = json.loads((BASE / name).read_text())
    b = json.loads((ROOT / name).read_text())
    ok = True
    for k in keys:
        same = close(num(a[k]), num(b[k]))
        print(f"  {name}:{k:28s} {'same' if same else 'DIFFERS'}")
        ok = ok and same
    return ok


def crosscheck():
    """Run the untouched original verifier on the fast engine's cache."""
    fast_jsonl = ROOT / f"cache{ROW}.jsonl"
    if not fast_jsonl.exists():
        print("crosscheck: no jsonl cache yet (run build.py --jsonl)")
        return None
    base_cache = BASE / f"cache{ROW}.jsonl"
    keep = BASE / f"cache{ROW}.jsonl.baseline"
    if not keep.exists():
        shutil.copy2(base_cache, keep)
    saved = base_cache.read_bytes()
    shutil.copy2(fast_jsonl, base_cache)
    try:
        r = subprocess.run([sys.executable, "verify.py", ROW], cwd=str(BASE),
                           capture_output=True, text=True)
    finally:
        # never leave the reference engine holding the fast engine's cache
        base_cache.write_bytes(saved)
    print("  original verify.py on the fast cache: rc =", r.returncode)
    if r.returncode != 0:
        print((r.stderr or r.stdout)[-800:])
    return r.returncode == 0


def main():
    print("== 1. local-jet cache ==")
    compare_cache()
    print("== 2. downstream results ==")
    ok_jet = compare_json(f"jet{ROW}.json",
                          ["period", "H", "C", "F", "CF", "K", "defect",
                           "norm_upper", "K_ratio_upper", "max_link",
                           "min_distance_fixed_chain", "time_tail_max",
                           "jet_radii", "crossings"])
    ok_tor = compare_json(f"torsion{ROW}.json",
                          ["s", "alpha", "sigma", "D", "detD", "scaled_2pi"])
    ok_tw = compare_json(f"twist_independent{ROW}.json", ["status", "detD", "D"])
    print("== 3. cross verification ==")
    ok_cross = crosscheck()
    print()
    print("downstream agreement:", ok_jet and ok_tor and ok_tw,
          "| original verifier accepts fast cache:", ok_cross)
    return 0 if (ok_jet and ok_tor and ok_tw and ok_cross) else 1


if __name__ == "__main__":
    sys.exit(main())
