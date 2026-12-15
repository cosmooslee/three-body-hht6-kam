"""Point recentered operating-point survey. NOT a global enclosure."""

import time, json, sys
from flint import arb, ctx
from kam.tm_cauchy import *
from kam.tm_cauchy import _time, _scalar
from kam.series import evaluate
from kam.algebra import ArbL1

ctx.prec = 200


def start(row):
    x, y, t, _ = map(arb, json.load(open("rows.json"))[row])
    return [arb(2), arb(1), arb(0), x, -2 * x, 2 * y], t


def survey(row):
    p, T = start(row)
    cnt = 0
    t = arb(0)
    best = float("inf")
    steps = []
    N, M = 26, 30
    nu = [arb("1e-20")] * 6
    total = time.perf_counter()
    while t < T:
        S = Series(ArbL1, M).build(p)
        h = arb(
            min(
                0.05,
                *[
                    (0.90e-32 / float(top(y[k] for y in S.Y))) ** (1 / k)
                    for k in range(N, M)
                    if top(y[k] for y in S.Y) > 0
                ],
            )
        )
        R = _scalar(p, nu, M, False)
        for _ in range(40):
            try:
                b = top(_time(R, h, h, N, M))
                if b < arb("1e-32"):
                    break
                h *= arb(min(0.995, 0.992 * (1e-32 / float(b)) ** (1 / N)))
            except Rejected:
                h /= 2
        else:
            raise RuntimeError
        cnt += 1
        a, x, y, *_ = p
        r = min(a, (x * x + y * y).sqrt(), ((a - x) * (a - x) + y * y).sqrt())
        if r < best:
            best = float(r)
            bestp = p, t, h, b
        steps.append((float(t), float(h), float(r), float(b)))
        t += h
        p = [a.mid() for a in evaluate(S, h, M)]
        if cnt % 300 == 0:
            print("probes", cnt, float(t), time.perf_counter() - total, flush=True)
    p, t, h, b = bestp
    print(
        "row",
        row,
        "steps",
        cnt,
        "min_h",
        min(a[1] for a in steps),
        "max_h",
        max(a[1] for a in steps),
        "closest sampled",
        best,
        "t",
        t,
        "h",
        h,
        "max_time_tail_here",
        b,
        "seconds",
        time.perf_counter() - total,
    )
    print("p", [str(x) for x in p])
    json.dump(
        dict(row=row, closest=[str(x.fmpq()) for x in p], h=str(h.fmpq()), stats=steps),
        open("probe" + row + ".json", "w"),
    )


if __name__ == "__main__":
    survey(sys.argv[1])
