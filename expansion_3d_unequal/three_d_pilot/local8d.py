"""Local validated flow pieces for the 8D chart (local8d).

Port of kam/local.py to the 8D SO(3)-reduced chart:

  * `Multi`   spatial jets in the 8 state variables with arb_series (time)
              coefficients (degrees 0..3; 1+8+36+120 = 165 monomials).
  * `fixed8`  degree-by-degree solution of the spatial variational ODEs along
              the time-Taylor solution (ported from kam/local.py::fixed).
  * `inflate8` Cauchy inflation of the degree-d jet by b_i / s^d.
  * `piece8`  one plan step for the multiprocessing cache: complex-box time
              tail (valid8d) + inflated spatial jet + residual enclosure.
"""
from __future__ import annotations

from itertools import combinations_with_replacement

from flint import arb, ctx, arb_mat, arb_series

import chart8d as C8
import valid8d as V8

NVARS = 8
modes = [list(combinations_with_replacement(range(NVARS), d)) for d in range(4)]
NMODES = [len(m) for m in modes]
_mindex = [{m: i for i, m in enumerate(modes[d])} for d in range(4)]
# TAY[(a,b)][k_index] = list of (i,j) pairs with modes[a][i] + modes[b][j] -> monomial k
TAY = {}
for a in range(4):
    for b in range(4 - a):
        k = a + b
        tabs = [[] for _ in range(NMODES[k])]
        for i, mi in enumerate(modes[a]):
            for j, mj in enumerate(modes[b]):
                m = tuple(sorted(mi + mj))
                tabs[_mindex[k][m]].append((i, j))
        TAY[(a, b)] = tabs


def _conv(Xa, Yb, tabs, zero):
    out = []
    for pairs in tabs:
        if not pairs:
            out.append(zero)
            continue
        s0 = None
        for i, j in pairs:
            t = Xa[i] * Yb[j]
            s0 = t if s0 is None else s0 + t
        out.append(s0)
    return out


class Multi:
    """Dense spatial jet in 8 variables (degrees 0..3) with arb_series coeffs."""

    __slots__ = ("l",)

    def __init__(self, layers):
        self.l = layers

    @staticmethod
    def const(s):
        return Multi([[s]])

    def _zero(self):
        return self.l[0][0] * 0

    def _pad(self, n):
        return self.l + [[] for _ in range(n - len(self.l))]

    def __add__(self, o):
        if not isinstance(o, (Multi, arb, arb_series, int, float)):
            return NotImplemented
        if isinstance(o, Multi):
            n = max(len(self.l), len(o.l))
            a = self._pad(n); b = o._pad(n)
            out = []
            for k in range(n):
                if not a[k] and not b[k]:
                    out.append([])
                elif not a[k]:
                    out.append(list(b[k]))
                elif not b[k]:
                    out.append(list(a[k]))
                else:
                    out.append([x + y for x, y in zip(a[k], b[k])])
            return Multi(out)
        out = [list(z) for z in self.l]
        out[0] = [out[0][0] + o] if out[0] else [o]
        return Multi(out)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, o):
        if not isinstance(o, (Multi, arb, arb_series, int, float)):
            return NotImplemented
        if isinstance(o, Multi):
            return self + (-o)
        out = [list(z) for z in self.l]
        out[0] = [out[0][0] - o] if out[0] else [-o]
        return Multi(out)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, (Multi, arb, arb_series, int, float)):
            return NotImplemented
        if isinstance(o, Multi):
            d = max(len(self.l), len(o.l)) - 1
            a = self._pad(d + 1); b = o._pad(d + 1)
            zero = self._zero()
            out = []
            for k in range(d + 1):
                acc = None
                for i in range(k + 1):
                    if not a[i] or not b[k - i]:
                        continue
                    part = _conv(a[i], b[k - i], TAY[(i, k - i)], zero)
                    acc = part if acc is None else [x + y for x, y in zip(acc, part)]
                out.append(acc if acc is not None else [])
            return Multi(out)
        return Multi([[v * o for v in z] for z in self.l])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, (Multi, arb, arb_series, int, float)):
            return NotImplemented
        if isinstance(o, Multi):
            return self * o.inv()
        return Multi([[v / o for v in z] for z in self.l])

    def __rtruediv__(self, o):
        return self.inv() * o

    def power(self, k, u0=None):
        maxdeg = len(self.l) - 1
        x = self._pad(maxdeg + 1)
        a = x[0][0]
        i = a.inv()
        if u0 is None:
            if k == -1:
                u0 = i
            elif k == -3 / 2:
                u0 = i * a.rsqrt()
            elif k == -1 / 2:
                u0 = a.rsqrt()
            elif k == 1 / 2:
                u0 = a.sqrt()
            else:
                raise ValueError("unsupported power %r" % (k,))
        u = [[u0]] + [[] for _ in range(maxdeg)]
        for m in range(1, maxdeg + 1):
            acc = None
            for j in range(1, m + 1):
                if not x[j]:
                    continue
                prod = _conv(x[j], u[m - j], TAY[(j, m - j)], self._zero())
                prod = [v * ((k + 1) * j - m) for v in prod]
                acc = prod if acc is None else [p + q for p, q in zip(acc, prod)]
            if acc is None:
                u.append([self._zero()] * NMODES[m])
            else:
                u[m] = [v * i / m for v in acc]
        return Multi(u)

    def inv(self):
        return self.power(-1)

    def sqrt(self):
        return self.power(0.5)

    def rsqrt(self):
        return self.power(-0.5)

    def sin(self):
        a = self.l[0][0]
        s0 = a.sin()
        c0 = a.cos()
        n = len(self.l)
        d = Multi([[self._zero()]] + [list(z) for z in self._pad(n)[1:]])
        d2 = d * d
        out = Multi.const(s0) - Multi.const(s0) * d2 * arb("0.5") + Multi.const(c0) * d
        if n > 3:
            d3 = d2 * d
            out = out - Multi.const(c0) * d3 / 6
        return out

    def cos(self):
        a = self.l[0][0]
        s0 = a.sin()
        c0 = a.cos()
        n = len(self.l)
        d = Multi([[self._zero()]] + [list(z) for z in self._pad(n)[1:]])
        d2 = d * d
        out = Multi.const(c0) - Multi.const(c0) * d2 * arb("0.5") - Multi.const(s0) * d
        if n > 3:
            d3 = d2 * d
            out = out + Multi.const(s0) * d3 / 6
        return out


def nonlinear8(X, fr):
    """The 8D chart field on spatial jets X (list of 8 Multi)."""
    return C8.vecfield8_direct(X, fr)


def _matrices(G, d, N):
    rows = [z.l[d] if d < len(z.l) else [] for z in G]
    items = [r[j] if r else arb_series([]) for r in rows for j in range(NMODES[d])]
    return [arb_mat(NVARS, NMODES[d], [w[k] for w in items]) for k in range(N - 1)]


def fixed8(coeffs, h, N, degree, fr):
    """Spatial jet of the time-h flow at the base point.

    coeffs: 8 lists of time-Taylor coefficients (length N) of the chart state.
    Returns D = [D1 (8 x 8), D2 (8 x 36), D3 (8 x 120)] as arb_mat."""
    old = ctx.cap
    ctx.cap = N
    try:
        X = [Multi([[arb_series(list(c[:N]))]]) for c in coeffs]
        D = []
        for d in range(1, degree + 1):
            for i, x in enumerate(X):
                if d == 1:
                    x.l.append([arb_series([arb(1 if j == i else 0)]) for j in range(NMODES[1])])
                else:
                    x.l.append([arb_series([arb(0)]) for _ in range(NMODES[d])])
            G = _matrices(nonlinear8(X, fr), d, N)
            if d == 1:
                A = G
                Y = [arb_mat(NVARS, NVARS, [int(i == j) for i in range(NVARS) for j in range(NVARS)])]
            else:
                Y = [arb_mat(NVARS, len(modes[d]))]
            for k in range(N - 1):
                z = A[k] if d == 1 else G[k]
                for j in range(k):
                    z = z + A[j] * Y[k - j]
                Y.append(z / (k + 1))
            if d < degree:
                for i, x in enumerate(X):
                    x.l[d] = [arb_series([w[i, j] for w in Y]) for j in range(NMODES[d])]
            w = Y[-1]
            for z in reversed(Y[:-1]):
                w = w * h + z
            D.append(w)
        return D
    finally:
        ctx.cap = old


def inflate8(D, b, s):
    """Add +/- b_i / s^d to every degree-d coefficient (b: 8 upper bounds)."""
    out = []
    for d, A in enumerate(D, 1):
        A = arb_mat(A)
        for i in range(NVARS):
            err = arb(0, arb(b[i]).abs_upper() / arb(s) ** d)
            for j in range(A.ncols()):
                A[i, j] = A[i, j] + err
        out.append(A)
    return out


def ballpack(x):
    return (tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))


def unpack(x):
    return arb(tuple(x[0])) + arb(0, arb(tuple(x[1])))


def fallback_fixed(B, h, N, degree, b, s, fr):
    return inflate8(fixed8(B, h, N, degree, fr), b, s)


R_FIXED = arb("0.01")


def piece8(job, fr):
    """One validated step (used by build8d via multiprocessing).

    job = (idx, raw, prec, N, width, space, deg)
      raw[0] = list of 8 centre strings (fmpq/str), raw[1] = h string."""
    from flint import fmpq

    idx, raw, prec, N, width, space, deg = job
    ctx.prec = prec
    R = R_FIXED

    def exact(q):
        a = arb(fmpq(q))
        assert a.is_exact(), "plan must be dyadic at working precision"
        return a

    p = list(map(exact, raw[0]))
    h = exact(raw[1])
    r = arb(width).abs_upper()
    s = arb(space).abs_upper()
    assert r > 0 and s > 0 and h > 0 and h <= arb("0.01")
    X = [a + V8.sym(r) for a in p]
    M = N + 4
    xbox = V8.complex_box(X, [s] * 8, fr)
    c17, _ = V8.series_ext(xbox, fr, M)
    b, E, R_used = V8.tail_for_step(c17, fr, h, N, M)
    if max(v.abs_upper() for v in b) > arb("1e-30"):
        raise ArithmeticError("tail over budget")
    cbox, _ = V8.series_ext(X, fr, N)
    B = [cbox[i] for i in range(8)]
    D = inflate8(fixed8(B, h, N, deg, fr), b, s)
    V, _ = V8.series_ext(p, fr, N + 14)
    Vc = [V[i] for i in range(8)]
    bc, _, _ = V8.tail_for_step(V, fr, h, N + 10, N + 14)
    yend = V8.evaluate_poly(Vc, h, order=N + 10)
    yenc = [q + V8.sym(e) for q, e in zip(yend, bc)]
    tube_poly = V8.evaluate_poly(B, arb(0).union(h), order=N)
    tube = [q + V8.sym(e) for q, e in zip(tube_poly, b)]
    if not (tube[0].lower() > 0 and tube[2].lower() > 0):
        raise ArithmeticError("chart tube leaves a>0, c>0")
    zt = tube[6]
    if not ((fr.mu * fr.mu - zt * zt).lower() > 0):
        raise ArithmeticError("sphere chart tube leaves |Z|<mu")
    deriv = C8.vecfield8_direct(tube, fr)[1] if tube[1].contains(0) else arb(0)
    end = [q + V8.sym(e) for q, e in zip(V8.evaluate_poly(B, h, order=N), b)]
    aa, bb, cc = tube[0], tube[1], tube[2]
    m = fr.m
    s13 = (m.c13 * aa - bb) * (m.c13 * aa - bb) + cc * cc
    s23 = (m.c23 * aa + bb) * (m.c23 * aa + bb) + cc * cc
    dist = min(aa.lower(), cc.lower(), s13.sqrt().lower(), s23.sqrt().lower())
    return (
        idx,
        [[ballpack(x) for x in A.entries()] for A in D],
        list(map(ballpack, yenc)),
        list(map(ballpack, [tube[1], deriv, end[1], max(b).abs_upper()])),
        dist.man_exp(),
    )
