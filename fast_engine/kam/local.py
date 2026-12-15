"""Accelerated degree-by-degree solution of the spatial jet ODE.
No C extensions beyond python-flint. Coefficients in ordinary powers of time."""

from flint import arb, arb_mat, arb_series, ctx
from itertools import combinations_with_replacement
from .tm_cauchy import symmetric, top, require, _scalar, _time
from .series import Series, evaluate
from .algebra import ArbL1, rhs_l1
from ._pack import pack, unpack

try:
    from . import _fast as _C
except Exception:                                    # pragma: no cover
    _C = None

# A monomial here is a sorted sequence of variable indices WITH repetition.
modes = [list(combinations_with_replacement(range(6), d)) for d in range(4)]


def plus(x, y):
    return {
        m: x[m] + y[m] if m in x and m in y else x[m] if m in x else y[m]
        for m in x.keys() | y.keys()
    }


def times(x, y, d):
    if not x or not y or len(next(iter(x))) + len(next(iter(y))) > d:
        return {}
    out = {}
    for a, p in x.items():
        for b, q in y.items():
            k = tuple(sorted(a + b))
            t = p * q
            out[k] = out[k] + t if k in out else t
    return out


class Multi:
    """Jet in space with arb_series coefficients, stored by layers."""

    def __init__(self, layers):
        self.l = layers

    def __add__(self, o):
        return Multi([plus(x, y) for x, y in zip(self.l, o.l)])

    def __neg__(self):
        return self * (-1)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if not isinstance(o, Multi):
            return Multi([{m: v * o for m, v in z.items()} for z in self.l])
        d = len(self.l) - 1
        out = []
        for k in range(d + 1):
            a = {}
            for j in range(k + 1):
                a = plus(a, times(self.l[j], o.l[k - j], d))
            out.append(a)
        return Multi(out)

    __rmul__ = __mul__

    def power(self, k):
        # u = x**k. Euler identity x E(u)= k u E(x) for spatial Euler operator.
        x = self.l
        a = x[0][()]
        i = a.inv()
        u = [{(): i if k == -1 else i * a.rsqrt()}]
        for m in range(1, len(x)):
            acc = {}
            for j in range(1, m + 1):
                prod = times(x[j], u[m - j], m)
                acc = plus(acc, {q: v * ((k + 1) * j - m) for q, v in prod.items()})
            u.append({q: v * i / m for q, v in acc.items()})
        return Multi(u)


def nonlinear(X):
    a, b, c, l, m, n = X
    i = a.power(-1)
    r = (b * b + c * c).power(arb(-3) / 2)
    u = ((a - b) * (a - b) + c * c).power(arb(-3) / 2)
    S = b * n - c * m
    W = n * i - 2 * S * i * i
    return [
        2 * l + m,
        2 * m + l + c * W,
        2 * n - S * i - b * W,
        -S * i * W - i * i - (a - b) * u,
        n * W - b * r + (a - b) * u,
        -m * W - c * r - c * u,
    ]


def _matrices(G, d, N):
    zero = arb_series([])
    rows = [z.l[d] for z in G]
    items = [r.get(m, zero) for r in rows for m in modes[d]]
    return [arb_mat(6, len(modes[d]), [w[k] for w in items]) for k in range(N - 1)]


def fixed_inflated(S, h, N, degree, b, s):
    """inflate(fixed(S, h, N, degree), b, s) computed inside the C core.

    Returns the packed layers exactly as the cache stores them, so the local step
    neither materialises the 6 x 35 jet matrices as Python balls nor packs them
    again.  The arithmetic is the same sequence as :func:`fixed` + :func:`inflate`.
    """
    _C.set_prec(ctx.prec)
    return _C.fixed_packed([[pack(y[k]) for k in range(N)] for y in S.Y],
                           pack(h), N, degree, [pack(x) for x in b], pack(s))


def _fast_fixed(S, h, N, degree):
    return (_C is not None and 1 <= degree <= 3 and N >= 2
            and type(S.Y[0][0]) is arb and all(len(y) >= N for y in S.Y))


def fixed(S, h, N, degree=3):
    """Uninflated time polynomial over *all bases* in S.Y[i][0].
    Use with coefficient-wise tails. h may be a signed time interval."""
    if _fast_fixed(S, h, N, degree):
        _C.set_prec(ctx.prec)
        out = _C.fixed([[pack(y[k]) for k in range(N)] for y in S.Y],
                       pack(h), N, degree)
        return [arb_mat(6, len(modes[d]), out[d - 1])
                for d in range(1, degree + 1)]
    old = ctx.cap
    ctx.cap = N
    try:
        X = [Multi([{(): arb_series(y[:N])}]) for y in S.Y]
        D = []
        for d in range(1, degree + 1):
            for i, x in enumerate(X):
                x.l.append({(i,): arb_series([arb(1)])} if d == 1 else {})
            G = _matrices(nonlinear(X), d, N)
            if d == 1:
                A = G
                Y = [arb_mat(6, 6, [int(i == j) for i in range(6) for j in range(6)])]
            else:
                Y = [arb_mat(6, len(modes[d]))]
            # Y'=A Y + G_d. For d=1 G provides A, not a forcing.
            for k in range(N - 1):
                z = A[k] if d == 1 else G[k]
                for j in range(k):
                    z = z + A[j] * Y[k - j]
                Y.append(z / (k + 1))
            if d < degree:
                for i, x in enumerate(X):
                    x.l[d] = {m: arb_series([w[i, j] for w in Y]) for j, m in enumerate(modes[d])}
            w = Y[-1]
            for z in reversed(Y[:-1]):
                w = w * h + z
            D.append(w)
        return D
    finally:
        ctx.cap = old


def inflate(D, b, s):
    for d, A in enumerate(D, 1):
        for i in range(6):
            err = symmetric(b[i] / s**d)
            for j in range(A.ncols()):
                A[i, j] = A[i, j] + err
    return D


def ballpack(x):
    return (tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))


def unpack(x):
    return arb(tuple(x[0])) + arb(0, arb(tuple(x[1])))


def piece(job):
    from flint import fmpq

    idx, raw, prec, N, width, space, deg = job
    ctx.prec = prec

    def exact(q):
        a = arb(fmpq(q))
        require(a.is_exact(), "plan must be dyadic at working precision")
        return a

    p = list(map(exact, raw[0]))
    h = exact(raw[1])
    r = exact(width)
    s = exact(space)
    require(r > 0 and s > 0 and h > 0, "bad plan")
    X = [a + symmetric(r) for a in p]
    M = N + 4
    T = _scalar(X, [s] * 6, M, True)
    b = _time(T, h, h, N, M)
    require(top(b) < arb("1e-34"), "tail over budget")
    B = Series(ArbL1, N).build(X)
    Dpack = fixed_inflated(B, h, N, deg, b, s) if _fast_fixed(B, h, N, deg) else None
    D = None if Dpack is not None else inflate(fixed(B, h, N, deg), b, s)
    # Separate residual at exact chain centre
    V = Series(ArbL1, N + 14).build(p)
    bc = _time(V, h, h, N + 10, N + 14)
    y = [q + symmetric(e) for q, e in zip(evaluate(V, h, N + 10), bc)]
    tube = [a + symmetric(e) for a, e in zip(evaluate(B, arb(0).union(h), N), b)]
    a, x, z = tube[:3]
    require(a > 0 and x * x + z * z > 0 and (a - x) * (a - x) + z * z > 0, "real tube")
    deriv = rhs_l1(*tube, ArbL1)[2] if z.contains(0) else arb(0)
    end = [a + symmetric(e) for a, e in zip(evaluate(B, h, N), b)]
    return (
        idx,
        Dpack if Dpack is not None else [[ballpack(x) for x in A.entries()] for A in D],
        list(map(ballpack, y)),
        list(map(ballpack, [z, deriv, end[2], top(b)])),
        min(
            a.lower(), (x * x + z * z).sqrt().lower(), ((a - x) * (a - x) + z * z).sqrt().lower()
        ).man_exp(),
    )
