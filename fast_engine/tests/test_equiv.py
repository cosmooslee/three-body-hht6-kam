"""Bit-for-bit equivalence tests between the C core and the Python engine.

Run from fast_engine/:  python tests/test_equiv.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from flint import arb, ctx, fmpq

import kam._fast as C
from kam.series import Series
from kam.algebra import ArbL1
from kam.tm_cauchy import symmetric
from kam.local import unpack, ballpack

ctx.prec = 200
C.set_prec(200)


def pack(x):
    return ballpack(x)


def same(a, b):
    """compare a python ball from the reference with the C core's ball"""
    return ballpack(a) == ballpack(b)


def cmp_series(y0, N, tag):
    import kam.series as SM
    keep, SM._C = SM._C, None          # reference: pure-Python recurrence
    try:
        S = Series(ArbL1, N).build(y0)
    finally:
        SM._C = keep
    out = C.series_build([pack(y) for y in y0], N)
    names = {"iq1": S.iq1, "r3i": S.r3i, "u3i": S.u3i}
    bad = 0
    first = None
    for i in range(6):
        for k in range(N):
            if not same(S.Y[i][k], out["Y"][i][k]):
                bad += 1
                if first is None:
                    first = ("Y", i, k, S.Y[i][k], out["Y"][i][k])
    for name, ref in names.items():
        got = out[name]
        for k in range(len(ref)):
            if not same(ref[k], got[k]):
                bad += 1
                if first is None:
                    first = (name, k, ref[k], got[k])
    print(f"{tag}: N={N} mismatches={bad}")
    if first is not None:
        print("  first mismatch:", first[0], first[1] if len(first) == 3 else first[1:3])
        print("   py :", first[-2])
        print("   c  :", first[-1])
    return bad


def main():
    row = json.loads((HERE.parent / "rows.json").read_text())
    x, y, T, _ = [arb(z) for z in row["1"]]
    p = [arb(2), arb(1), arb(0), x, -2 * x, 2 * y]
    bad = 0
    bad += cmp_series(p, 30, "row1 exact")
    bad += cmp_series([a + symmetric(arb("1e-30")) for a in p], 30, "row1 width")
    bad += cmp_series([a + symmetric(arb("2e-4")) for a in p], 34, "row1 space")
    bad += cmp_series([arb(i + 1) / 3 for i in range(6)], 12, "generic")
    # complex build
    x0 = [arb(2) + symmetric(arb("1e-30")), arb(1) + symmetric(arb("1e-30")),
          symmetric(arb("1e-30")), x + symmetric(arb("1e-30")),
          (-2 * x) + symmetric(arb("1e-30")), 2 * y + symmetric(arb("1e-30"))]
    from flint import acb
    cs = [acb(a + symmetric(arb("1e-4")), symmetric(arb("1e-4"))) for a in x0]
    SM = __import__("kam.series", fromlist=["x"])
    keep, SM._C = SM._C, None
    try:
        S = Series(ArbL1, 20).build(cs)
    finally:
        SM._C = keep
    packed = []
    for a in cs:
        packed.append((ballpack(a.real), ballpack(a.imag)))
    out = C.series_build_acb(packed, 20)
    bad2 = 0
    for i in range(6):
        for k in range(20):
            if not same(S.Y[i][k].real, out["Y"][i][k].real) or \
               not same(S.Y[i][k].imag, out["Y"][i][k].imag):
                bad2 += 1
    print("acb build mismatches:", bad2)
    return bad + bad2


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
