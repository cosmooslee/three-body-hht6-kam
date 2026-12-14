"""Validated time tail for the six-dimensional reduced vector field.
Requires only python-flint and the supplied Series, ArbL1. See AUDIT.md for proof.
The time disc can have radius exactly |h|. The optional Cauchy disc is in SPACE.
"""

from flint import arb, acb, arb_poly, acb_poly
from .series import Series, evaluate
from .algebra import ArbL1


class Rejected(ArithmeticError):
    pass


def require(ok, msg):
    if not ok:
        raise Rejected(msg)


def up(x):
    x = x if isinstance(x, acb) else arb(x)
    require(x.is_finite(), "nonfinite bound")
    return x.abs_upper()


def top(xs):
    return max(map(up, xs), default=arb(0))


def symmetric(r):
    return arb(0, up(r))


def norm(P, start=0):
    return up(sum((c.abs_upper() for c in P.coeffs()[start:]), arb(0)))


# (a,b) encloses a nominal expression of norm <= a and a perturbation of
# norm <= b. All operations here are on nonnegative bounds only.
class Pair:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, y):
        return Pair(self.a + y.a, self.b + y.b)

    __sub__ = __add__

    def __neg__(self):
        return self

    def __mul__(self, y):
        if isinstance(y, Pair):
            return Pair(self.a * y.a, self.b * (y.a + y.b) + self.a * y.b)
        return Pair(self.a * y, self.b * y)

    __rmul__ = __mul__


def field(x, i, r, u):
    a, b, c, l, m, n = x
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


def _base(x):
    return x.v[0] if hasattr(x, "v") else x


def _scalar(p, widths, M, complex_box):
    x = []
    for a, w in zip(p, widths, strict=True):
        t = symmetric(w)
        x.append(acb(a + t, t) if complex_box else a + t)
    require(
        x[0].real > 0
        and (x[1] * x[1] + x[2] * x[2]).real > 0
        and ((x[0] - x[1]) * (x[0] - x[1]) + x[2] * x[2]).real > 0,
        "initial branch",
    )
    return Series(ArbL1, M).build(x)


def _enclose(S, R, M):
    """Wiener-norm bound from index M, for scalar Series over an initial box."""
    require(R > 0 and M >= 3, "order or time")
    C = acb_poly if isinstance(S.Y[0][0], acb) else arb_poly
    scale = [arb(1)]
    for i in range(1, M):
        scale.append(scale[-1] * R)

    def poly(cs, n):
        require(len(cs) >= n, "series too short")
        return C([cs[k] * scale[k] for k in range(n)])

    P = [poly(y, M) for y in S.Y]
    a, b, c = P[:3]
    s = b * b + c * c
    t = (a - b) * (a - b) + c * c
    I, U, V = [poly(y, M - 1) for y in (S.iq1, S.r3i, S.u3i)]
    # Low coefficients cancel IDENTICALLY for the exact Taylor prefixes.
    # Only interval enclosures of high coefficients are used.
    di = norm(a * I, M - 1)
    du = norm(s * s * s * U * U, M - 1)
    dv = norm(t * t * t * V * V, M - 1)
    H = [norm(z, M - 1) for z in field(P, I, U, V)]
    A = [norm(z) for z in P]
    B, D = norm(b), norm(a - b)
    ns, nt, ni, nu, nv = map(norm, (s, t, I, U, V))
    require(
        a[0].real > norm(a, 1) and s[0].real > norm(s, 1) and t[0].real > norm(t, 1),
        "polynomial tube",
    )

    def test(E):
        da, db, dc = E[:3]

        def square_diff(a, d):
            return d * (2 * a + d)

        ds = square_diff(B, db) + square_diff(A[2], dc)
        dt = square_diff(D, da + db) + square_diff(A[2], dc)
        require(
            a[0].real > norm(a, 1) + da
            and s[0].real > norm(s, 1) + ds
            and t[0].real > norm(t, 1) + dt,
            "collision or branch",
        )
        ei = up(di + da * ni)
        require(ei < 1, "reciprocal defect")
        ip = Pair(ni, ni * ei / (1 - ei))

        def inv32(n, d, w, e0):
            e = up(e0 + w * w * d * (3 * n * n + 3 * n * d + d * d))
            require(e < 1, "inverse square root defect")
            v = (1 - e).sqrt()
            return Pair(w, w * e / (v * (1 + v)))

        g = field(
            [Pair(x, y) for x, y in zip(A, E)], ip, inv32(ns, ds, nu, du), inv32(nt, dt, nv, dv)
        )
        return [up(R * (z + w.b) / M) for z, w in zip(H, g)]

    zero = [arb(0)] * 6
    base = test(zero)
    if top(base).is_zero():
        return zero
    pad = top(base) / 1024
    E = [up(2 * z + pad) for z in base]
    for _ in range(24):
        J = test(E)
        if all(x <= y for x, y in zip(J, E)):
            return E
        E = [max(x, up(y * 5 / 4 + pad)) for x, y in zip(E, J)]
    raise Rejected("time bootstrap failed")


def _radii(nu):
    if isinstance(nu, (list, tuple)):
        require(len(nu) == 6, "need six radii")
        return list(map(up, nu))
    return [up(nu)] * 6


def _time(S, h, R, N, M):
    E = _enclose(S, R, M)
    scale = (h / R) ** M
    powers = [h**j for j in range(N, M)]
    return [
        up(e * scale + sum((a.abs_upper() * p for a, p in zip(y[N:M], powers)), arb(0)))
        for e, y in zip(E, S.Y)
    ]


def _affine(series):
    """Check the input is p+y in the supplied 6-var ring or a scalar p."""
    x = [y[0] for y in series.Y]
    if not hasattr(x[0], "v"):
        return 0
    d = x[0].ctx.deg
    for i, a in enumerate(x):
        require(a.ctx is x[0].ctx and a.ctx.nvars == 6, "expected six variables")
        for m, z in zip(a.ctx.mons[1:], a.v[1:], strict=True):
            require((z - int(sum(m) == 1 and m[i] == 1)).is_zero(), "expected p+y")
    return d


def tail_bound(series, h, N, M, nu, rho_disc, extra=None):
    """Six positive upper bounds for the requested C0 error, or None.
    Inputs are fresh unaltered kam.series.Series from p or p+y, with M>=N.
    nu is an actual upper bound, not a floating approximation rounded down.
    For scalar p, nu!=0: by default use the SAME constant polynomial for
    the whole box (includes the initial offset). For the exact time tail
    alone pass extra={'time_only':True}. For ring series the default
    includes all omitted spatial degrees of the retained polynomial.
    Set extra={'space':'...'} to choose an absolute spatial polyradius.
    All nonzero code paths fail closed. No derivative claim from C0.
    """
    try:
        h = up(h)
        R = h if rho_disc is None else arb(rho_disc).upper()
        require(
            R.is_finite()
            and R >= h
            and h > 0
            and 1 <= N <= M
            and M >= 3
            and len(series.Y) == 6
            and all(len(y) >= M for y in series.Y),
            "arguments",
        )
        w = _radii(nu)
        v = top(w)
        d = _affine(series)
        p = [_base(y[0]) for y in series.Y]
        S = _scalar(p, w, M, False)
        ans = _time(S, h, R, N, M)
        opt = extra if isinstance(extra, dict) else {}
        if v.is_zero() or opt.get("time_only", False):
            return ans
        # Cauchy along a single spatial ray bounds a WHOLE homogeneous
        # layer, with no dimension/combinatorial factor.
        s = up(opt.get("space", max(arb("1e-6").upper(), up(4 * v))))
        require(s > v, "spatial radius")
        T = _scalar(p, [s] * 6, max(2, N), True)
        z = v / s
        factor = z ** (d + 1) / (1 - z)
        for i, y in enumerate(T.Y):
            bound = sum((y[k].abs_upper() * h**k for k in range(1, N)), arb(0))
            ans[i] = up(ans[i] + factor * bound + (w[i] if d == 0 else 0))
        return ans
    except (ArithmeticError, ValueError, OverflowError):
        return None


def coefficient_tail(series, h, N, M, space, rho_disc=None):
    """Return (6 time tails on a spatial polydisc, certified radius).
    If T_i is returned, add +/- T_i / s**|alpha| to coefficient alpha of
    the time-polynomial jet. The polydisc is about EVERY real input base
    in the constant term of the initial series. Raises Rejected on failure.
    """
    h = up(h)
    R = h if rho_disc is None else arb(rho_disc).upper()
    require(R.is_finite() and R >= h and h > 0 and 1 <= N <= M and M >= 3, "arguments")
    s = up(space)
    require(s > 0, "spatial radius")
    S = _scalar([_base(y[0]) for y in series.Y], [s] * 6, M, True)
    return _time(S, h, R, N, M), s


def add_coefficient_tails(jet, T, s):
    """Inflate a fixed-time jet in place. The input must be a fresh six-
    variable identity-seeded time-polynomial flow jet at the same bases."""
    require(len(jet) == 6 and len(T) == 6 and s > 0, "shape")
    for a, e in zip(jet, T):
        require(a.ctx.nvars == 6, "wrong coordinates")
        for j, m in enumerate(a.ctx.mons):
            a.v[j] += symmetric(e / s ** sum(m))
    return jet


def choose_clean_step(series, hmax, eps, N, M, nu, *, extra=None, refine=4):
    """Validated local selector. Returns (h, polynomial jet, C0 bounds).
    hmax is an upper cap. Bisection refines a feasible dyadic proposal.
    No old E transport, event landing, or derivative assertion is implicit.
    """
    hi = arb(hmax).lower()
    tol = arb(eps).lower()
    require(hi > 0 and tol > 0, "step cap/tolerance")
    lo = arb(0)
    h = hi
    best = None
    n = 0
    for _ in range(96):
        T = tail_bound(series, h, N, M, nu, h, extra)
        if T is not None and top(T) <= tol:
            lo, best = h, T
            if lo == hi or n >= refine:
                break
        else:
            hi = h
        if best is not None:
            if n >= refine:
                break
            n += 1
        h = ((lo + hi) / 2).mid()
    if best is None:
        raise Rejected("no accepted step")
    return lo, evaluate(series, lo, order=N), best
