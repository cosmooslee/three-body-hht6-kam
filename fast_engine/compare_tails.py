"""Conservative real Taylor-Lagrange comparison. This is not CAPD."""

from test_bounds import point, start, pointseries
from kam.tm_cauchy import require, top, tail_bound, symmetric, Rejected
from kam.algebra import ArbL1, rhs_l1
from kam.series import Series
from flint import arb, ctx


def lagrange(p, h, N=26, parts=1):
    # First construct a real a priori Picard tube on each subinterval.
    # Taylor-Lagrange uses the ORIGINAL h**N, not the slice length.
    x = [z + symmetric("1e-20") for z in p]
    dt = arb(0).union(h / parts)
    out = arb(0)
    for _ in range(parts):
        B = x
        for j in range(24):
            a, b, c = B[:3]
            require(a > 0 and b * b + c * c > 0 and (a - b) * (a - b) + c * c > 0, "tube failed")
            f = rhs_l1(*B, ArbL1)
            P = [a + dt * v for a, v in zip(x, f)]
            if all(a.contains_interior(b) for a, b in zip(B, P)):
                break
            B = [v + symmetric(2 * v.rad() / 5 + arb("1e-55")) for v in P]
        else:
            raise Rejected("Picard inclusion")
        Y = Series(ArbL1, N + 1).build(B)
        out = max(out, top(y[N] for y in Y.Y))
        x = [a + h * v / parts for a, v in zip(x, f)]
    return (h**N * out).upper()


if __name__ == "__main__":
    ctx.prec = 200
    for name, (p, h) in [
        ("start", (start("6")[0], arb(".03"))),
        ("six", point(6)),
        ("two", point(2)),
    ]:
        print(name, float(h))
        for k in [1, 4]:
            try:
                print("Taylor-Lagrange", k, float(lagrange(p, h, parts=k)))
            except Rejected as e:
                print("no inclusion", e)
        S = pointseries(p, 0)
        for r in [1, 2, 8, 12, 14, 25]:
            z = tail_bound(S, h, 26, 30, "1e-20", h * r, dict(time_only=True))
            print("bootstrap", r, None if z is None else float(top(z)))
