"""Generate a candidate chain and rigorously check each local time tail.
No assertion yet that the boxes link up. Run verify.py for that test."""

import sys, time, json
from pathlib import Path
from flint import arb, ctx
from kam.series import Series, evaluate
from kam.algebra import ArbL1
from kam.tm_cauchy import _scalar, _time, Rejected, top, symmetric


def load(n):
    return list(map(arb, json.loads(Path("rows.json").read_text())[str(n)]))


def make(n, N=30, bits=200):
    start = time.perf_counter()
    ctx.prec = bits
    x, y, T, _ = load(n)
    p = [z.mid() for z in [arb(2), arb(1), arb(0), x, -2 * x, 2 * y]]
    target = (T - arb("1e-12")).mid()
    t = arb(0)
    steps = []
    M = N + 4
    space = arb("0.0002").upper()
    width = arb("1e-30").upper()
    tol = arb("1e-34")
    while t < target:
        S = Series(ArbL1, N + 10).build(p)
        A = _scalar([a + symmetric(width) for a in p], [space] * 6, M, True)
        h = arb(
            min(
                0.075,
                *[
                    (0.65e-34 / float(top(y[k] for y in A.Y))) ** (1 / k)
                    for k in range(N, M)
                    if top(y[k] for y in A.Y) > 0
                ],
            )
        )
        h = min(h, (target - t).mid())
        for _ in range(40):
            try:
                b = top(_time(A, h, h, N, M))
                if b < tol:
                    break
                h *= arb(min(0.99, 0.98 * (1e-34 / float(b)) ** (1 / N)))
            except Rejected:
                h /= 2
        else:
            raise RuntimeError
        steps.append([[str(a.fmpq()) for a in p], str(h.fmpq())])
        t = (t + h).mid()
        p = [a.mid() for a in evaluate(S, h, N + 10)]
        if len(steps) % 500 == 0:
            print(n, "steps", len(steps), float(t), time.perf_counter() - start, flush=True)
    print("row", n, len(steps), "time", t, "q3", p[2], "seconds", time.perf_counter() - start)
    return dict(
        row=n,
        precision=bits,
        N=N,
        space=str(space.fmpq()),
        width=str(width.fmpq()),
        steps=steps,
        end=[str(x.fmpq()) for x in p],
    )


if __name__ == "__main__":
    n = int(sys.argv[1])
    p = make(n, *map(int, sys.argv[2:]))
    Path(f"plan{n}.json").write_text(json.dumps(p))
