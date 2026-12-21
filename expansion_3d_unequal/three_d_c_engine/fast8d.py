"""Python wrapper around the _fast8d C core (same arithmetic as three_d_pilot).

Provides:
  fr_packed(fr)                 -> list of 17 packed arb frame constants
  series_ext(y0, fr, N)         -> 17 x N arb/acb ball lists (Picard loop)
  fixed8(B, fr, h, N, deg)      -> [D1, D2, D3] arb_mat layers of the spatial jet
"""
from __future__ import annotations

import sys
from pathlib import Path

from flint import arb, acb, ctx, arb_mat

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "three_d_pilot"
if str(PILOT) not in sys.path:
    sys.path.insert(0, str(PILOT))

import _fast8d as C  # noqa: E402


def pack(x):
    return (tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))


def unpack(t):
    return arb(tuple(t[0])) + arb(0, arb(tuple(t[1])))


def pack_acb(z):
    return (pack(z.real), pack(z.imag))


def fr_packed(fr):
    m = fr.m
    vals = [m.m1, m.m2, m.m3, m.mu12, m.mu3, m.c13, m.c23, fr.mu,
            fr.f1[0], fr.f1[1], fr.f1[2], fr.f2[0], fr.f2[1], fr.f2[2],
            fr.f3[0], fr.f3[1], fr.f3[2]]
    return [pack(v) for v in vals]


def series_ext(y0, fr, N, frp=None):
    """Port of valid8d.series_ext: 17 x N Taylor coefficients (list of lists)."""
    if frp is None:
        frp = fr_packed(fr)
    C.set_prec(ctx.prec)
    if isinstance(y0[0], acb):
        return C.series_ext_acb([pack_acb(z) for z in y0], frp, int(N))
    return C.series_ext_arb([pack(y) for y in y0], frp, int(N))


def fixed8(B, fr, h, N, deg, packed=False, frp=None):
    """Port of local8d.fixed8: spatial jet of the time-h flow at the box centre.

    B: 8 lists of N arb (time-Taylor coefficients of the chart state).
    Returns [D1 (8x8), D2 (8x36), D3 (8x120)] as arb_mat (or packed lists)."""
    if frp is None:
        frp = fr_packed(fr)
    C.set_prec(ctx.prec)
    out = C.fixed8([[pack(x) for x in c[:N]] for c in B], frp, pack(h), int(N), int(deg),
                   1 if packed else 0)
    if packed:
        return out
    ncols = (8, 36, 120)
    return [arb_mat(8, ncols[d - 1], out[d - 1]) for d in range(1, deg + 1)]
