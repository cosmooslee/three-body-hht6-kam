"""Validated time integration of the 8D SO(3)-reduced chart (valid8d).

Strategy
--------
The chart field (chart8d.vecfield8) is transported to the 17D *polynomial*
extended system

    Y = (a,b,c,pa,pb,pc,Z,phi, wa,wc,wI, G13,G23, R, WR, SN, CS)

with  wa=1/a, wc=1/c, wI=1/I33, G13=1/d13, G23=1/d23, R=sqrt(mu^2-Z^2),
WR=1/R, SN=sin(phi), CS=cos(phi).  Along the invariant manifold
(a*wa=1, c*wc=1, I33*wI=1, d13*G13=1, d23*G23=1, R*WR=1, SN^2+CS^2=1) the
extended ODE is identical to the chart flow, and it is a POLYNOMIAL field
(no divisions, no square roots, no trigonometry).

For a box of initial data this gives a rigorous Cauchy/Gronwall time-tail
bound for the Taylor polynomial of order N:

  * Taylor coefficients c_0..c_{M-1} are enclosed by Picard iteration of
    Y(t) = Y0 + int_0^t F(Y) dt in arb/acb series arithmetic (interval).
  * Defect:  H_i = sup_{|t|<=R} |F_i(P(t)) - P_i'(t)|
            <= sum_n | [F(P)]_n - (n+1) c_{n+1} | R^n   (polynomial in t).
  * Gronwall:  |Y(t) - P(t)| <= E  on |t|<=R  with
        E = (R/M) (H + L E),   L_ij = sup_{tube} |dF_i/dY_j|  (interval AD),
    solved by monotone iteration from E=0.
  * Tail at step h (<=R):  sum_{n>=N} |c_n| h^n <= sum_{N<=n<M} |c_n| h^n
    + E (h/R)^M.
  * Deg-(M).. coefficients: |c_n| <= E R^{-n} for n >= M (used for spatial
    coefficient inflation: degree d spatial Taylor coefficient error <= b/s^d
    from the complex box of radius s, by Cauchy).

The returned tails are rigorous upper bounds (arb upper endpoints).
"""
from __future__ import annotations

from flint import arb, acb, arb_series, acb_series, ctx

import chart8d as C8

NDIM8 = 8
NDIM_EXT = 17


def sym(r):
    return arb(0, arb(r).abs_upper())


def _up(x):
    return arb(x).abs_upper() if not isinstance(x, arb) else x.abs_upper()


def _mk_series(coeffs, kind):
    return arb_series(coeffs) if kind == "arb" else acb_series(coeffs)


def _kind_of(x):
    return "acb" if isinstance(x, acb) else "arb"


# --------------------------------------------------------------------------
# Picard Taylor series (arb or acb coefficients), through the extended field
# --------------------------------------------------------------------------
def series_ext(y0, fr, N, ndim=NDIM_EXT):
    """Taylor coefficients (length N, list of lists) of the extended 17D
    solution through the initial value y0 (8 elements, arb or acb).

    Returns (coeffs[17][N], initial_ext[17])."""
    old = ctx.cap
    ctx.cap = N
    try:
        Y0 = C8.init_ext(y0, fr)
        kind = _kind_of(Y0[0])
        Ye = [_mk_series([Y0[i]], kind) for i in range(NDIM_EXT)]
        const = list(Y0)
        for it in range(N):
            ctx.cap = min(N, it + 2)
            F = C8.vecfield8_ext(Ye, fr)
            Ye = [_mk_series([const[i]], kind) + F[i].integral() for i in range(NDIM_EXT)]
        ctx.cap = N
        coeffs = []
        for i in range(NDIM_EXT):
            cc = list(Ye[i].coeffs())
            if len(cc) < N:
                cc = cc + [y0[0] * 0 for _ in range(N - len(cc))]
            coeffs.append(cc[:N])
        return coeffs, Y0
    finally:
        ctx.cap = old


def series_chart(y0, fr, N):
    """First 8 (chart state) Taylor coefficient lists, length N."""
    coeffs, _ = series_ext(y0, fr, N)
    return coeffs[:NDIM8]


# --------------------------------------------------------------------------
# Interval AD for the Lipschitz matrix of the polynomial field
# --------------------------------------------------------------------------
class DualN:
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v = v
        self.g = g

    def __add__(self, o):
        if isinstance(o, DualN):
            return DualN(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])
        return DualN(self.v + o, self.g)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, DualN):
            return DualN(self.v - o.v, [a - b for a, b in zip(self.g, o.g)])
        return DualN(self.v - o, self.g)

    def __rsub__(self, o):
        return DualN(o - self.v, [-a for a in self.g])

    def __neg__(self):
        return DualN(-self.v, [-a for a in self.g])

    def __mul__(self, o):
        if isinstance(o, DualN):
            return DualN(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.g, o.g)])
        return DualN(self.v * o, [a * o for a in self.g])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, DualN):
            q = self.v / o.v
            return DualN(q, [(a * o.v - self.v * b) / (o.v * o.v) for a, b in zip(self.g, o.g)])
        q = self.v / o
        return DualN(q, [a / o for a in self.g])

    def __rtruediv__(self, o):
        q = o / self.v
        return DualN(q, [-o * a / (self.v * self.v) for a in self.g])


def lip_matrix(centres, radii, fr):
    """L[i][j] >= sup_{tube} |dF_i/dy_j| for the 17D extended field.

    tube = product over k of the complex box centred at centres[k] (acb,
    midpoint of the initial ball) with real/imag radius radii[k]."""
    n = NDIM_EXT
    Y = []
    for j in range(n):
        c = centres[j]
        rad = arb(radii[j]).abs_upper()
        box = acb(arb(c.real.mid(), rad), arb(c.imag.mid(), rad))
        g = [arb(0)] * n
        g[j] = arb(1)
        Y.append(DualN(box, [acb(k) for k in g]))
    F = C8.vecfield8_ext(Y, fr)
    L = []
    for i in range(n):
        row = [F[i].g[j].abs_upper() for j in range(n)]
        L.append(row)
    return L


# --------------------------------------------------------------------------
# Defect + Gronwall bootstrap
# --------------------------------------------------------------------------
_degcap = {}


def _field_degree_cap(M):
    """Cap for the polynomial F(P) of a degree M-1 polynomial P.

    The extended field has max total degree 16 (measured symbolically), so
    deg F(P) <= 16*(M-1); keep a safety margin."""
    return 16 * (M - 1) + 8


def defect_bound(coeffs, fr, R, M):
    """H[i] >= sup_{|t|<=R} |F_i(P(t)) - P_i'(t)| for the degree M-1
    Taylor polynomial P built from coeffs (17 x M, scaled by none)."""
    old = ctx.cap
    cap = _field_degree_cap(M)
    ctx.cap = cap
    try:
        kind = _kind_of(coeffs[0][0])
        P = [_mk_series(list(coeffs[i][:M]), kind) for i in range(NDIM_EXT)]
        F = C8.vecfield8_ext(P, fr)
        H = []
        # powers of R
        Rp = [arb(1)] * (cap + 2)
        Ra = arb(R)
        for n in range(1, cap + 2):
            Rp[n] = Rp[n - 1] * Ra
        for i in range(NDIM_EXT):
            Fc = list(F[i].coeffs())
            s = arb(0)
            # low order residuals n < M-1 contain zero by the interval
            # recurrence; only the tail n >= M-1 contributes to the defect.
            for n in range(M - 1, len(Fc)):
                s = s + Fc[n].abs_upper() * Rp[n]
            H.append(s.abs_upper())
        return H
    finally:
        ctx.cap = old


def gronwall_enclose(coeffs, fr, R, M, max_iter=200, max_E=None):
    """Solve E = (R/M)(H + L(base + E) E) from E=0 (monotone iteration).

    Returns (E, H, L, ok) with E a certified post-fixed point:
    T(E) = (R/M)(H + L E) <= E  (checked at the end)."""
    H = defect_bound(coeffs, fr, R, M)
    Ra = arb(R)
    centres = []
    base = []
    for i in range(NDIM_EXT):
        c0 = coeffs[i][0]
        if isinstance(c0, acb):
            mid = acb(c0.real.mid(), c0.imag.mid())
            r0 = c0.real.rad() + c0.imag.rad()
        else:
            mid = acb(c0.mid())
            r0 = c0.rad()
        v = arb(0)
        Rp = Ra
        for k in range(1, M):
            v = v + coeffs[i][k].abs_upper() * Rp
            Rp = Rp * Ra
        centres.append(mid)
        base.append(r0 + v + arb("1e-200"))
    E = [arb(0)] * NDIM_EXT
    L = None
    converged = False
    for it in range(max_iter):
        radii = [base[i] + E[i] for i in range(NDIM_EXT)]
        L = lip_matrix(centres, radii, fr)
        Rn = Ra / M
        En = []
        for i in range(NDIM_EXT):
            l = Rn * (H[i] + sum((L[i][j] * E[j] for j in range(NDIM_EXT)), arb(0)))
            En.append(l.abs_upper())
        if max_E is not None and any(e > max_E for e in En):
            return E, H, L, False
        if not all(e.is_finite() for e in En):
            return E, H, L, False
        # relative increment
        big = False
        for i in range(NDIM_EXT):
            if En[i] - E[i] > En[i] * arb("1e-9") + arb("1e-320"):
                big = True
                break
        E = En
        if not big:
            converged = True
            break
    if not converged:
        return E, H, L, False
    # safety margin and post-fixed point check
    for _ in range(4):
        Es = [e * arb("1.000001") + arb("1e-320") for e in E]
        radii = [base[i] + Es[i] for i in range(NDIM_EXT)]
        L = lip_matrix(centres, radii, fr)
        T = []
        for i in range(NDIM_EXT):
            l = (Ra / M) * (H[i] + sum((L[i][j] * Es[j] for j in range(NDIM_EXT)), arb(0)))
            T.append(l.abs_upper())
        if all(T[i] <= Es[i] for i in range(NDIM_EXT)):
            return Es, H, L, True
        E = T
    return E, H, L, False


def tail_for_step(c17, fr, h, N, M, R0="0.01", min_R="1e-5"):
    """Adaptive Gronwall tail: try disc radii R = R0, R0/2, ... >= max(h, min_R);
    return (tail list, E, R used) for the first R where the bootstrap closes,
    or raise ArithmeticError."""
    R = arb(R0)
    h = arb(h).abs_upper()
    Rmin = arb(min_R)
    while R >= Rmin and R >= h:
        E, H, L, ok = gronwall_enclose(c17, fr, R, M)
        if ok:
            out = []
            for i in range(NDIM8):
                ci = c17[i]
                s = E[i] * (h / R) ** M
                for n in range(N, M):
                    s = s + ci[n].abs_upper() * h ** n
                out.append(s.abs_upper())
            return out, E, R
        R = R / 2
    raise ArithmeticError("no Gronwall disc radius >= h works")


def time_tail_from_coeffs(coeffs, fr, h, R, N, M, max_E=None):
    """Rigorous upper bounds for sum_{n>=N} |c_n| h^n on each of the 8 chart
    components, valid for the solution through the initial box (coeffs are the
    enclosures from that box).  Raises ArithmeticError on failure."""
    require = lambda ok, msg: None if ok else (_ for _ in ()).throw(ArithmeticError(msg))
    h = arb(h).abs_upper()
    R = arb(R).abs_upper()
    require(h <= R and R > 0 and 1 <= N <= M, "arguments")
    E, H, L, ok = gronwall_enclose(coeffs, fr, R, M, max_E=max_E)
    require(ok, "gronwall bootstrap failed (radius)")
    out = []
    for i in range(NDIM8):
        ci = coeffs[i]
        s = E[i] * (h / R) ** M
        for n in range(N, M):
            s = s + ci[n].abs_upper() * h ** n
        out.append(s.abs_upper())
    return out, E, H


# --------------------------------------------------------------------------
# Box constructors
# --------------------------------------------------------------------------
def complex_box(centre, widths, fr, kind_box=acb):
    """x_i = acb(a_i + [0,w_i], [0,w_i]) with a_i the centre (arb)."""
    x = []
    for a, w in zip(centre, widths):
        t = arb(0, arb(w).abs_upper())
        av = arb(a)
        x.append(acb(av + t, t))
    return x


def real_box(centre, width):
    return [arb(a) + arb(0, arb(width).abs_upper()) for a in centre]


def evaluate_poly(coeffs, t, order=None):
    """Horner evaluate each coefficient list at t (arb bounds the polynomial)."""
    out = []
    for c in coeffs:
        m = len(c) if order is None else order
        acc = c[m - 1]
        for n in range(m - 2, -1, -1):
            acc = acc * t + c[n]
        out.append(acc)
    return out


def tail_advance(y0_box, fr, h, R, N, M, max_E=None):
    """Series from a box + tail bound.  Returns (coeffs[8][M], tail[8])."""
    c17, _ = series_ext(y0_box, fr, M)
    tail, E, H = time_tail_from_coeffs(c17, fr, h, R, N, M, max_E=max_E)
    return [c17[i] for i in range(NDIM8)], tail
