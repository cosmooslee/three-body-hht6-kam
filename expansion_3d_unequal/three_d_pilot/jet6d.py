"""Cubic jet of the 6D Poincare return map P: x6 -> x6 around the O9(1.0)
fixed point, in the truncated ring R6 = RingContext(6,3) (84 monomials).

State: 12 ring elements (12D Jacobi state as a degree <= 3 polynomial in the
6 section-coordinate deviations delta = x6 - x6*).  Integration: time-Taylor
steps whose coefficients are ring elements (taylor3d.TaylorStep is generic
over the coefficient type), with midpoint re-centering each step.

At t = T the landing time tau is solved in the ring by Newton:
    g(T + tau) = x(T+tau).y(T+tau) = 0           (tau is a ring element)
then  P(x6* + delta) = pi6( state(T + tau) )  is a ring element per output.

Checkpointed (jet6d_ckpt.json) so the integration can be resumed across
short shell calls.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

from flint import arb, ctx

import chart3d as C
from section6d import Section6D
from taylor3d import TaylorStep, _sqrt
from ring6d import RingContext, RElem
from monodromy6d import ArbMasses, jacobi12_from_params

BITS = 200
NORD = 30
TOL = 1e-24
HMAX = 0.08
RHO = 0.02          # polydisc radius used to bound the jet coefficients
BUDGET = 240.0


def _elem_ub(a, rho):
    if hasattr(a, "ctx") and hasattr(a, "v"):
        return float(a.ctx.bound(a.v, rho).abs_upper())
    return float(abs(a).abs_upper())


def mid_elem(a):
    return type(a)(a.ctx, [c.mid() for c in a.v])


def setup():
    ctx.prec = BITS
    d = json.load(open("o9_refined.json"))
    p = [arb(d["refined"][k]) for k in ("z0", "vx", "vy", "vz", "T")]
    T = p[4]
    ma = ArbMasses()
    y0 = jacobi12_from_params(p)
    q0, p0, M0 = C.chart_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    E = C.H(q0, p0, M0, ma)
    r, v = C.rv_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    ms = (ma.m1, ma.m2, ma.m3)
    L0 = [sum(ms[i] * C._cross(r[i], v[i])[k] for i in range(3)) for k in range(3)]
    M0f = [float(x) for x in M0]
    cx = [M0f[1] * (-0.5) - M0f[2] * 0.7,
          M0f[2] * 0.3 - M0f[0] * (-0.5),
          M0f[0] * 0.7 - M0f[1] * 0.3]
    nf = math.sqrt(sum(t * t for t in cx))
    f3 = [arb(t / nf) for t in cx]
    sec = Section6D(ma, E, L0, f3)
    sec.set_axis_from_M(M0)
    x6star = [q0[0], q0[2], sec.Zstar, p0[0], p0[2], arb(0)]
    R = RingContext(6, 3)
    return sec, x6star, T, R


def zero_elem(R):
    return RElem(R, [arb(0)] * R.size)


def build_initial_jet(sec, x6star, R):
    evars = []
    for i in range(6):
        v = [arb(0)] * R.size
        v[0] = x6star[i]
        e = tuple(1 if k == i else 0 for k in range(6))
        v[R.index[e]] = arb(1)
        evars.append(RElem(R, v))
    return evars


def step_h_ring(S, tol, hmax, rho):
    h = hmax
    N = S.N
    for k in range(N - 6, N):
        ck = 0.0
        for i in range(12):
            ck = max(ck, _elem_ub(S.coef[i][k], rho))
        if ck > 0:
            hh = (tol / ck) ** (1.0 / k)
            if hh < h:
                h = hh
    return h


def save_ckpt(t, y, rows=None):
    data = {"t": str(float(t)), "t_arb": str(t),
            "y": [[str(c) for c in v.v] for v in y]}
    with open("jet6d_ckpt.json", "w") as f:
        json.dump(data, f)


def load_ckpt(R):
    d = json.load(open("jet6d_ckpt.json"))
    t = arb(d["t_arb"])
    y = [RElem(R, [arb(s) for s in row]) for row in d["y"]]
    return t, y


def landing(sec, R, yT, NORD=NORD):
    S = TaylorStep(yT, NORD)
    tau = zero_elem(R)
    zero = zero_elem(R)
    for _ in range(6):
        ys = S.eval(tau)
        ds = S.eval(tau, deriv=1)
        g = ys[0] * ys[3] + ys[1] * ys[4] + ys[2] * ys[5]
        dg = (ds[0] * ys[3] + ys[0] * ds[3] + ds[1] * ys[4] + ys[1] * ds[4]
              + ds[2] * ys[5] + ys[2] * ds[5])
        tau = tau - g / dg
    yl = S.eval(tau)
    out = sec.project(yl)
    return out, tau


def main():
    t0 = time.time()
    sec, x6star, T, R = setup()
    if os.path.exists("jet6d_ckpt.json"):
        t, y = load_ckpt(R)
        print("resumed at t =", float(t), flush=True)
    else:
        t = arb(0)
        x6 = build_initial_jet(sec, x6star, R)
        y = sec.embed(x6)
        y = [RElem(R, list(v.v)) for v in y]
        print("initial jet built", flush=True)
    nstep = 0
    while t < T:
        S = TaylorStep(y, NORD)
        h = step_h_ring(S, TOL, HMAX, RHO)
        rem = float(T - t)
        if h >= rem:
            h = rem
        hh = arb(h)
        if t + hh >= T:
            hh = T - t
        y = [mid_elem(v) for v in S.eval(hh, order=NORD - 2)]
        t = t + hh
        nstep += 1
        if nstep % 20 == 0:
            print(f"  t={float(t):.4f} h={float(hh):.4e} elapsed={time.time()-t0:.1f}s", flush=True)
        if time.time() - t0 > BUDGET:
            save_ckpt(t, y)
            print("checkpoint saved at t =", float(t), flush=True)
            return
    print("reached T, solving landing", flush=True)
    out, tau = landing(sec, R, y)
    rows = []
    for i in range(6):
        v = out[i]
        row = {}
        for exp in R.mons[1:]:
            row["".join(map(str, exp))] = str(v.v[R.index[exp]])
        rows.append(row)
    data = dict(
        bits=BITS, order=NORD, tol=TOL, hmax=HMAX, rho=RHO,
        x6star=[str(x) for x in x6star],
        T=str(T),
        tau=[str(c) for c in tau.v],
        jet=rows,
        const=[str(v.v[0]) for v in out],
    )
    with open("jet6d_raw.json", "w") as f:
        json.dump(data, f, indent=1)
    print("saved jet6d_raw.json  elapsed", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
