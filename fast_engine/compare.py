"""Compare fast Taylor coefficients against the supplied slow ring recurrence."""

from kam.local import *
from kam.algebra import RingL1
from kam.ring import RingContext, RElem
from plan import load


def compare(N=12):
    ctx.prec = 200
    x, y, t, _ = load(6)
    X = [arb(2), arb(1), arb(0), x, -2 * x, 2 * y]
    h = arb("0.03")
    S = Series(ArbL1, N).build(X)
    F = fixed(S, h, N)
    ring = RingContext(6, 3)
    J = []
    for i, x in enumerate(X):
        v = ring.const(x)
        v[ring.index[tuple(int(i == j) for j in range(6))]] = arb(1)
        J.append(RElem(ring, v))
    U = evaluate(Series(RingL1(ring), N).build(J), h)
    for d, Q in enumerate(F, 1):
        errs = []
        for i in range(6):
            for j, m in enumerate(modes[d]):
                z = Q[i, j] - U[i].v[ring.index[tuple(m.count(k) for k in range(6))]]
                require(z.contains(0), "different coefficient")
                errs.append(z)
        print(d, len(errs), top(errs))


if __name__ == "__main__":
    compare(30)
