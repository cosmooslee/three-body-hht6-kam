"""Local checks and measurements. Survey points are exact dyadic stress inputs.
No assertion that a re-centered trajectory proves a global enclosure."""

from flint import ctx, arb, fmpq
from kam.tm_cauchy import *
from kam.ring import RElem, RingContext
from kam.algebra import RingL1
from scan import start
from time import perf_counter
from pathlib import Path
import json


def point(n):
    data = json.loads(Path(f"probe{n}.json").read_text())
    return [arb(fmpq(x)) for x in data["closest"]], arb(fmpq(data["h"]))


def pointseries(p, d, N=26, M=30):
    if not d:
        return Series(ArbL1, M).build(p)
    c = RingContext(6, d)
    a = []
    for j, x in enumerate(p):
        v = c.const(x)
        v[c.index[tuple(int(i == j) for i in range(6))]] = arb(1)
        a.append(RElem(c, v))
    return Series(RingL1(c), M).build(a)


def tests():
    ctx.prec = 200
    p, _ = start("6")
    tol = arb("1e-32")
    for d in (0, 2, 3):
        t = perf_counter()
        S = pointseries(p, d)
        built = perf_counter() - t
        t = perf_counter()
        b = tail_bound(S, "0.03", 26, 30, "1e-20" if d else 0, "0.03")
        require(b and top(b) < tol, "opening step")
        print(
            "start degree",
            d,
            "bound",
            float(top(b)),
            "build",
            built,
            "validator",
            perf_counter() - t,
        )
        require(tail_bound(S, "0.03", 26, 30, 0, "0.02") is None, "short disc")
        if d:
            h, Q, b = choose_clean_step(S, "0.05", tol, 26, 30, "1e-20")
            print("selected", float(h), float(top(b)))
            require(top(b) <= tol, "selector")
            T, s = coefficient_tail(S, h, 26, 30, "0.0002")
            add_coefficient_tails(Q, T, s)
        else:
            require(
                top(tail_bound(S, ".03", 26, 30, "1e-20", ".03")) >= arb("9e-21"), "initial term"
            )
            require(tail_bound(S, ".03", 26, 30, 2, ".03") is None, "collision")
    for row in [6, 2]:
        p, h = point(row)
        S = pointseries(p, 0)
        R = tail_bound(S, h, 26, 30, "1e-20", h, {"time_only": True})
        require(R and top(R) < tol, "near encounter")
        a = top(y[26] for y in S.Y) * arb(".03") ** 26
        print(
            "encounter",
            row,
            "h",
            float(h),
            "time bound",
            float(top(R)),
            "first omitted at .03",
            float(a),
        )
        r = tail_bound(S, ".03", 26, 30, "1e-20", ".03", {"time_only": True})
        print("test .03", None if r is None else float(top(r)))
        require(r is None or top(r) > tol, "reject oversize")
        lo = h
        hi = arb(32) * h
        for _ in range(17):
            m = ((lo + hi) / 2).mid()
            z = tail_bound(S, h, 26, 30, "1e-20", m, {"time_only": True})
            if z and top(z) < tol:
                lo = m
            else:
                hi = m
        print("also accepted disc multiple", float(lo / h))


if __name__ == "__main__":
    tests()
