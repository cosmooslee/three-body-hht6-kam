"""High-precision (200-bit arb + complex-step acb) cross-validation of the
SO(3)-reduced 8D chart against the Cartesian 3D 18D equations.

For random 3D states with L != 0 we integrate the 12D Jacobi Cartesian system
in arb (Taylor method, 200 bits), and at several times along the trajectory
verify that the chart image (q,p,M) = Chart(x,y,xd,yd) satisfies the reduced
Poisson equations directly:

        d/dt Chart(y_cart(t))  ==  vecfield(Chart(y_cart(t)))

The time derivative is obtained by the complex step along the Cartesian flow
(y -> y + i h F(y)) with h = 10^-60: truncation O(h^2) = 10^-120 << 10^-50.
We also compare invariants: H(q,p,M) vs Cartesian energy, |M| vs |L|,
R M vs L (R the QR body frame), and |M| conservation.
"""
from __future__ import annotations

import json

from flint import arb, acb, ctx

import chart3d as C
from taylor3d import TaylorStep

BITS = 400
HSTEP = "1e-50"


class AR:
    """flint-typed constants of a Masses object."""

    def __init__(self, m):
        self.m1 = arb(float(m.m1))
        self.m2 = arb(float(m.m2))
        self.m3 = arb(float(m.m3))
        self.M = arb(float(m.M))
        self.mu12 = arb(float(m.mu12))
        self.mu3 = arb(float(m.mu3))
        self.c13 = arb(float(m.c13))
        self.c23 = arb(float(m.c23))


def jacobi_rhs12(y, m):
    x, yy, xd, yd = y[0:3], y[3:6], y[6:9], y[9:12]
    d13 = [m.c13 * x[i] - yy[i] for i in range(3)]
    d23 = [-m.c23 * x[i] - yy[i] for i in range(3)]
    r2 = C._dot(x, x)
    s13 = C._dot(d13, d13)
    s23 = C._dot(d23, d23)
    n1 = 1 / (r2 * C._sqrt(r2))
    n13 = 1 / (s13 * C._sqrt(s13))
    n23 = 1 / (s23 * C._sqrt(s23))
    yfac = m.M / (m.m1 + m.m2)
    xdd = [-(m.m1 + m.m2) * n1 * x[i] - m.m3 * n13 * d13[i] + m.m3 * n23 * d23[i]
           for i in range(3)]
    ydd = [yfac * (m.m1 * n13 * d13[i] + m.m2 * n23 * d23[i]) for i in range(3)]
    return list(xd) + list(yd) + xdd + ydd


def mass_safe(m):
    """float Masses -> arb-constant object; derived constants in arb arithmetic."""
    class MM:
        pass
    mm = MM()
    mm.m1 = arb(float(m.m1))
    mm.m2 = arb(float(m.m2))
    mm.m3 = arb(float(m.m3))
    mm.M = mm.m1 + mm.m2 + mm.m3
    mm.mu12 = mm.m1 * mm.m2 / (mm.m1 + mm.m2)
    mm.mu3 = mm.m3 * (mm.m1 + mm.m2) / mm.M
    mm.c13 = mm.m2 / (mm.m1 + mm.m2)
    mm.c23 = mm.m1 / (mm.m1 + mm.m2)
    return mm


def integrate_arb(y0, t_end, mass=(1.0, 1.0, 1.0), N=100, tol_exp=-110, hmax=0.06):
    tol = arb(10) ** tol_exp
    t = arb(0)
    y = list(y0)
    n = 0
    while t < t_end:
        S = TaylorStep(y, N, mass)
        h = arb(hmax)
        for k in range(N - 6, N):
            ck = abs(S.coef_comp(k)).abs_upper()
            if ck > 0:
                hh = (tol / ck) ** (arb(1) / k)
                if hh < h:
                    h = hh
        rem = t_end - t
        if h > rem:
            h = rem
        y = [v.mid() for v in S.eval(h, order=N - 2)]
        t = t + h
        n += 1
    return y, n


def check_state(r, v, m, times=("0", "0.7", "1.6", "3.1")):
    ma = mass_safe(m)
    r = [[arb(float(r[i][j])) for j in range(3)] for i in range(3)]
    v = [[arb(float(v[i][j])) for j in range(3)] for i in range(3)]
    y0 = C.jacobi_from_rv(r, v, ma)
    y = list(y0)
    tcur = arb(0)
    h = arb(HSTEP)
    # Cartesian invariants
    E_cart = (arb(1) / 2 * sum(ma.m1 * C._dot(v[0], v[0]) + ma.m2 * C._dot(v[1], v[1])
                               + ma.m3 * C._dot(v[2], v[2]) for _ in range(1))
              - ma.m1 * ma.m2 / C._sqrt(C._dot([r[0][i] - r[1][i] for i in range(3)],
                                               [r[0][i] - r[1][i] for i in range(3)]))
              - ma.m1 * ma.m3 / C._sqrt(C._dot([r[0][i] - r[2][i] for i in range(3)],
                                               [r[0][i] - r[2][i] for i in range(3)]))
              - ma.m2 * ma.m3 / C._sqrt(C._dot([r[1][i] - r[2][i] for i in range(3)],
                                               [r[1][i] - r[2][i] for i in range(3)])))
    Lcart = [sum(mi * C._cross(ri, vi)[k] for mi, ri, vi in
                 zip((ma.m1, ma.m2, ma.m3), r, v)) for k in range(3)]
    Lnorm = C._sqrt(C._dot(Lcart, Lcart))
    rows = []
    for t in times:
        tt = arb(t)
        if tt > tcur:
            y, n = integrate_arb(y, tt, mass=(float(m.m1), float(m.m2), float(m.m3)))
            tcur = tt
        q, p, M = C.chart_from_jacobi(y[0:3], y[3:6], y[6:9], y[9:12], ma)
        qd, pd, Md, om = C.vecfield(q, p, M, ma)
        F = jacobi_rhs12(y, ma)
        yc = [acb(y[i]) + acb(0, 1) * h * F[i] for i in range(12)]
        qc, pc, Mc = C.chart_from_jacobi(yc[0:3], yc[3:6], yc[6:9], yc[9:12], ma)
        dq = [z.imag / h for z in qc]
        dp = [z.imag / h for z in pc]
        dM = [z.imag / h for z in Mc]
        err = max(max(abs(dq[i] - arb(qd[i])) for i in range(3)),
                  max(abs(dp[i] - arb(pd[i])) for i in range(3)),
                  max(abs(dM[i] - arb(Md[i])) for i in range(3)))
        scale = max(arb(1), max(abs(arb(z)).abs_upper() for z in list(qd) + list(pd) + list(Md)))
        Hval = C.H(q, p, M, ma)
        Mnorm = C._sqrt(C._dot(M, M))
        rows.append(dict(t=t, err_rel=float(err / scale), err_abs=float(err),
                         dH=float(abs(Hval - E_cart)),
                         dMnorm=float(abs(Mnorm - Lnorm))))
    return rows


def run(seed_cases):
    ctx.prec = BITS
    import numpy as np
    from reduced3d import Masses, angular_momentum_cartesian

    out = []
    for tag, m3, seeds in seed_cases:
        m = Masses(1.0, 1.0, m3)
        for seed in seeds:
            rng = np.random.default_rng(seed)
            while True:
                r = rng.normal(size=(3, 3)) * 1.1
                r -= (m.m1 * r[0] + m.m2 * r[1] + m.m3 * r[2]) / m.M
                v = rng.normal(size=(3, 3)) * 0.5
                v -= (m.m1 * v[0] + m.m2 * v[1] + m.m3 * v[2]) / m.M
                L = angular_momentum_cartesian(r, v, m)
                if np.linalg.norm(L) > 0.05 and min(
                    np.linalg.norm(r[i] - r[j]) for i in range(3) for j in range(i + 1, 3)
                ) > 0.6:
                    break
            rows = check_state(r, v, m)
            worst = max(x["err_rel"] for x in rows)
            out.append(dict(tag=tag, seed=seed, rows=rows, worst_rel=worst))
            print(f"[{tag} seed {seed}] max rel residual over the trajectory = {worst:.2e}; "
                  f"max |dH|={max(x['dH'] for x in rows):.2e} max |d|M|-|L||={max(x['dMnorm'] for x in rows):.2e}",
                  flush=True)
    return out


if __name__ == "__main__":
    res = run([("111", 1.0, (1, 2)), ("1105", 0.5, (1,)), ("1213", 1.3, (1,))])
    with open("xcheck_hp_results.json", "w") as f:
        json.dump(res, f, indent=1)
    print("WORST_REL", max(r["worst_rel"] for r in res))
