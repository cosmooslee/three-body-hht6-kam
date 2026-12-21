"""400-bit Gauss-Newton refinement of the 3D periodic orbit O9(1.0) of
Li & Liao (2025, arXiv:2508.08568), followed by verification of the symmetry
S = (time reversal) o (rotation by pi about z) o (1<->2) at T/2.

Initial condition family (m1=m2=1, m3=1):
   r1=(-1,0,0), r2=(1,0,0), r3=(0,0,z0)
   v1=(vx,vy,vz), v2=(vx,vy,-vz), v3=(-2vx,-2vy,0)
Unknowns p = (z0, vx, vy, vz, T)  (5).
Residual (6 conditions at t=T/2):
   r1 - Rz(pi) r2 = 0   (3)      v1 + Rz(pi) v2 = 0   (3)
The remaining Fix(S) conditions (r3x=r3y=v3z=0) follow from COM and the
symmetry; they are checked in the final verification.

12D Jacobi state used by the integrator:
   x = r1-r2, y = r3-(r1+r2)/2,  xd, yd
   x'' = -2 x/|x|^3 - d13/|d13|^3 + d23/|d23|^3,   d13 = x/2 - y, d23 = -x/2 - y
   y'' = (3/2) ( d13/|d13|^3 + d23/|d23|^3 )
"""
from __future__ import annotations

import json
import sys
from flint import arb, ctx, arb_mat

from taylor3d import TaylorStep

BITS = 400
NDIG = 110
NORD = 100
TOL_EXP = -120
HMAX = 0.08

PRINTED = dict(z0="0.192548096928661", vx="0.333884106665291",
               vy="0.539782494938433", vz="0.00361054528535772",
               T="19.6566389794529")
MASSES = (1.0, 1.0, 1.0)


def state_from_params(p, m=MASSES):
    z0, vx, vy, vz = p[0], p[1], p[2], p[3]
    x = [arb(-2), arb(0), arb(0)]                     # r1-r2
    y = [arb(0), arb(0), z0]                          # r3 - (r1+r2)/2
    xd = [arb(0), arb(0), 2 * vz]                     # v1-v2
    yd = [-3 * vx, -3 * vy, arb(0)]                   # v3-(v1+v2)/2
    return x + y + xd + yd


def rv_from_jacobi12(y):
    """COM-free r1,r2,r3 and v1,v2,v3 from the 12D Jacobi state (m1=m2=1,m3=1)."""
    x, yy, xd, yd = y[:3], y[3:6], y[6:9], y[9:12]
    r1 = [x[i] / 2 - yy[i] / 3 for i in range(3)]
    r2 = [-x[i] / 2 - yy[i] / 3 for i in range(3)]
    r3 = [2 * yy[i] / 3 for i in range(3)]
    v1 = [xd[i] / 2 - yd[i] / 3 for i in range(3)]
    v2 = [-xd[i] / 2 - yd[i] / 3 for i in range(3)]
    v3 = [2 * yd[i] / 3 for i in range(3)]
    return (r1, r2, r3), (v1, v2, v3)


def jacobi12_from_rv(r, v):
    x = [r[0][i] - r[1][i] for i in range(3)]
    y = [r[2][i] - (r[0][i] + r[1][i]) / 2 for i in range(3)]
    xd = [v[0][i] - v[1][i] for i in range(3)]
    yd = [v[2][i] - (v[0][i] + v[1][i]) / 2 for i in range(3)]
    return x + y + xd + yd


def integrate_to(y0, t_end, N=NORD, tol_exp=TOL_EXP, hmax=HMAX, m=MASSES,
                 ret_steps=False):
    """Taylor steps with midpoint re-centering (truncation < 10^tol_exp/step)."""
    tol = arb(10) ** tol_exp
    t = arb(0)
    y = list(y0)
    steps = 0
    while t < t_end:
        S = TaylorStep(y, N, m)
        # step bound from the top coefficients (guards a structurally vanishing c_{N-1})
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
        steps += 1
    return (y, steps) if ret_steps else (y, steps)


def fixS_conditions(y):
    """r1 - Rz r2 (3) and v1 + Rz v2 (3); Rz(a_x,a_y,a_z)=(-a_x,-a_y,a_z)."""
    r, v = rv_from_jacobi12(y)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    c = [r[0][i] - Rz(r[1])[i] for i in range(3)]
    c += [v[0][i] + Rz(v[1])[i] for i in range(3)]
    return c


def all_fixS_conditions(y):
    r, v = rv_from_jacobi12(y)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    return ([r[0][i] - Rz(r[1])[i] for i in range(3)]
            + [v[0][i] + Rz(v[1])[i] for i in range(3)]
            + [r[2][0], r[2][1], v[2][2]])


def residual_half(p, N=NORD, tol_exp=TOL_EXP):
    y0 = state_from_params(p)
    yh, n = integrate_to(y0, p[4] / 2, N, tol_exp)
    return fixS_conditions(yh), yh, n


def maxabs(v):
    return max(abs(x) for x in v)


def _res_job(arg):
    strs, N, tol_exp = arg
    ctx.prec = BITS
    p = [arb(s) for s in strs]
    F, _, n = residual_half(p, N, tol_exp)
    return [str(x) for x in F], n


def refine(iters=8, verbose=True, pool_size=4):
    import multiprocessing as mp

    ctx.prec = BITS
    p = [arb(PRINTED[k]) for k in ("z0", "vx", "vy", "vz", "T")]
    h = arb(10) ** (-50)
    hist = []
    pool = mp.Pool(pool_size)
    try:
        for it in range(iters):
            args = []
            base = [str(x) for x in p]
            args.append((base, NORD, TOL_EXP))
            for k in range(5):
                pp = [arb(s) for s in base]
                pp[k] = pp[k] + h
                args.append(([str(x) for x in pp], NORD, TOL_EXP))
            outs = pool.map(_res_job, args)
            F = [arb(x) for x in outs[0][0]]
            n = outs[0][1]
            f = maxabs(F)
            hist.append(float(f))
            if verbose:
                print(f"iter {it}: |F|={float(f):.3e}  steps={n}", flush=True)
            if f < arb(10) ** (-NDIG):
                break
            J = []
            for k in range(5):
                Fp = [arb(x) for x in outs[k + 1][0]]
                J.append([(Fp[i] - F[i]) / h for i in range(6)])
            A = arb_mat(5, 5, [sum(J[i][r] * J[j][r] for r in range(6))
                               for i in range(5) for j in range(5)])
            b = [-sum(J[i][r] * F[r] for r in range(6)) for i in range(5)]
            dp = A.solve(arb_mat(5, 1, b))
            p = [p[i] + dp[i, 0] for i in range(5)]
    finally:
        pool.close()
    return p, hist


def dec(x, digits=NDIG):
    s = x.str(digits)
    if s.startswith("["):
        s = s[1:].split(" +/")[0]
    return s


if __name__ == "__main__":
    ctx.prec = BITS
    p, hist = refine()
    z0, vx, vy, vz, T = p
    for k, v in zip(("z0", "vx", "vy", "vz", "T"), p):
        print(k, dec(v))
    y0 = state_from_params(p)
    yh, nh = integrate_to(y0, T / 2)
    Fh = all_fixS_conditions(yh)
    yT, nT = integrate_to(y0, T)
    closure = [yT[i] - y0[i] for i in range(12)]
    print("all 9 Fix(S) conditions at T/2:", [float(x) for x in Fh])
    print("full-period closure |y(T)-y(0)| =", float(maxabs(closure)))
    # invariants (COM-free)
    r, v = rv_from_jacobi12(y0)
    abs2 = lambda a: a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
    Tkin = (abs2(v[0]) + abs2(v[1]) + abs2(v[2])) / 2
    U = (1 / arb(2)
         + 1 / ((r[0][0] - r[2][0]) ** 2 + (r[0][1] - r[2][1]) ** 2 + (r[0][2] - r[2][2]) ** 2).sqrt()
         + 1 / ((r[1][0] - r[2][0]) ** 2 + (r[1][1] - r[2][1]) ** 2 + (r[1][2] - r[2][2]) ** 2).sqrt())
    E = Tkin - U
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    L = [cross(r[0], v[0])[i] + cross(r[1], v[1])[i] + cross(r[2], v[2])[i] for i in range(3)]
    mu = (L[0] * L[0] + L[1] * L[1] + arb(L[2].abs_upper()) ** 2).sqrt()
    print("E =", E.str(50))
    print("L =", [L[i].str(50) for i in range(3)])
    print("|L| =", mu.str(50))
    out = dict(
        source="Li & Liao 2025 arXiv:2508.08568 O_9(1.0) m3=1",
        bits=BITS, digits=NDIG, order=NORD, tol_exp=TOL_EXP,
        masses=list(MASSES),
        printed=PRINTED,
        refined={k: dec(v) for k, v in zip(("z0", "vx", "vy", "vz", "T"), p)},
        diff_printed={k: float((v - arb(PRINTED[k])).abs_upper()) for k, v in
                      zip(("z0", "vx", "vy", "vz", "T"), p)},
        fixS_residual_half=[float(x) for x in Fh],
        closure_abs_upper=float(maxabs(closure)),
        E=dec(E, 60), L=[dec(l, 60) for l in L], absL=dec(mu, 60),
        hist=hist, steps_half=nh, steps_full=nT,
    )
    with open("o9_refined.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote o9_refined.json")
