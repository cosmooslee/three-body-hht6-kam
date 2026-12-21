"""C-accelerated 8D chart local pieces (drop-in replacement for local8d.piece8).

Uses _fast8d for the 17D Picard time-Taylor series (valid8d.series_ext) and
for the spatial 3-jet recurrence (local8d.fixed8).  The remaining cheap
checks (tail_for_step in Python, evaluate_poly, chart-tube checks) are the
same calls as local8d.piece8.
"""
from __future__ import annotations

from flint import arb, fmpq

import chart8d as C8
import valid8d as V8
import local8d as L8
import fast8d as F8


def series_ext(y0, fr, N, frp=None):
    return F8.series_ext(y0, fr, N, frp=frp), None


def fixed8(B, fr, h, N, deg, frp=None):
    return F8.fixed8(B, fr, h, N, deg, frp=frp)


def piece8(job, fr, frp=None):
    """One validated step (same contract as local8d.piece8)."""
    idx, raw, prec, N, width, space, deg = job
    from flint import ctx
    ctx.prec = prec
    if frp is None:
        frp = F8.fr_packed(fr)
    R = L8.R_FIXED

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
    c17 = F8.series_ext(xbox, fr, M, frp=frp)
    b, E, R_used = V8.tail_for_step(c17, fr, h, N, M)
    if max(v.abs_upper() for v in b) > arb("1e-30"):
        raise ArithmeticError("tail over budget")
    cbox = F8.series_ext(X, fr, N, frp=frp)
    B = [cbox[i] for i in range(8)]
    D = L8.inflate8(F8.fixed8(B, fr, h, N, deg, frp=frp), b, s)
    V = F8.series_ext(p, fr, N + 14, frp=frp)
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
        [[L8.ballpack(x) for x in A.entries()] for A in D],
        list(map(L8.ballpack, yenc)),
        list(map(L8.ballpack, [tube[1], deriv, end[1], max(b).abs_upper()])),
        dist.man_exp(),
    )
