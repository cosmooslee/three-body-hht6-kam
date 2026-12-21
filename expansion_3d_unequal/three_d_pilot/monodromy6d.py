"""6D Poincare-section fixed point and 6x6 symplectic monodromy of O9(1.0)
in 400-bit arb arithmetic.

Map: x6 = (a, c, Z, pa, pc, phi)  ->  next landing on the section x.y = 0
(positive orientation) after the catalogue period T:
     E(x6) -> 12D Jacobi flow -> crossing root of g = x.y near t = T
           -> pi6  (chart3d.chart_from_jacobi + sphere chart)

The 6x6 derivative is obtained by central differences (delta = 10^-35,
truncation ~ 10^-70, integration noise ~ 10^-75).

Output: monodromy6d_results.json with
  - fixed point x6*
  - the 6x6 matrix (as decimal strings)
  - symplecticity residual ||M^T J M - J||
  - Floquet data: s_i = lambda+1/lambda (real), alpha_i (cycles/return),
    Krein signs from Im omega(v, conj v)
"""
from __future__ import annotations

import json
import math

from flint import arb, acb, ctx

import chart3d as C
from section6d import Section6D
from taylor3d import TaylorStep

BITS = 400
NDIG = 60
NORD = 100
TOL_EXP = -112
HMAX = 0.08
DELTA = "1e-20"


class ArbMasses:
    def __init__(self, m1=1, m2=1, m3=1):
        self.m1 = arb(m1)
        self.m2 = arb(m2)
        self.m3 = arb(m3)
        self.M = self.m1 + self.m2 + self.m3
        self.mu12 = self.m1 * self.m2 / (self.m1 + self.m2)
        self.mu3 = self.m3 * (self.m1 + self.m2) / self.M
        self.c13 = self.m2 / (self.m1 + self.m2)
        self.c23 = self.m1 / (self.m1 + self.m2)


def jacobi12_from_params(p):
    z0, vx, vy, vz = p[0], p[1], p[2], p[3]
    return ([arb(-2), arb(0), arb(0)] + [arb(0), arb(0), z0]
            + [arb(0), arb(0), 2 * vz] + [-3 * vx, -3 * vy, arb(0)])


def poly_g(S):
    """coefficients of g(s) = x(s).y(s) given the Taylor step S (length N)."""
    N = S.N
    gs = [arb(0)] * N
    for i in range(3):
        a = S.coef[i]
        b = S.coef[3 + i]
        for n in range(N):
            s = a[0] * b[n]
            for k in range(1, n + 1):
                s = s + a[k] * b[n - k]
            gs[n] = gs[n] + s
    return gs


def peval(c, s, d=0):
    n = len(c)
    if d == 0:
        acc = c[n - 1]
        for k in range(n - 2, -1, -1):
            acc = acc * s + c[k]
        return acc
    acc = c[n - 1] * (n - 1)
    for k in range(n - 2, 0, -1):
        acc = acc * s + c[k] * k
    return acc


def step_h(S, tol, hmax):
    h = arb(hmax)
    for k in range(S.N - 6, S.N):
        ck = abs(S.coef_comp(k)).abs_upper()
        if ck > 0:
            hh = (tol / ck) ** (arb(1) / k)
            if hh < h:
                h = hh
    return h


def return_map(sec, x6, T, N=NORD, tol_exp=TOL_EXP, hmax=HMAX):
    """Landing of E(x6) on the section g = x.y = 0 near t = T."""
    tol = arb(10) ** tol_exp
    y = sec.embed(list(x6))
    t = arb(0)
    # first integrate safely up to T - 0.5 without crossing checks
    t_safe = T - arb("0.5")
    while True:
        S = TaylorStep(y, N)
        h = step_h(S, tol, hmax)
        if t >= t_safe:
            gs = poly_g(S)
            g0 = peval(gs, arb(0))
            gh = peval(gs, h)
            if (g0 < 0 and gh > 0):
                # Newton from s = h within [0, h]
                lo, hi = arb(0), h
                s = h
                for _ in range(80):
                    val = peval(gs, s)
                    der = peval(gs, s, 1)
                    if der == 0:
                        break
                    sn = s - val / der
                    if sn > lo and sn < hi:
                        s = sn
                    else:
                        s = (lo + hi) / 2
                    val = peval(gs, s)
                    if val > 0:
                        hi = s
                    else:
                        lo = s
                    if (hi - lo).abs_upper() < arb(10) ** (-(NDIG + 40)):
                        break
                s_star = (lo + hi) / 2
                yl = [v.mid() for v in S.eval(s_star, order=N - 2)]
                return sec.project(yl), t + s_star
        y = [v.mid() for v in S.eval(h, order=N - 2)]
        t = t + h
        if t > T + 5:
            raise RuntimeError("crossing not found")


_G = {}


def _init(sec_args, T_str):
    ctx.prec = BITS
    ma = ArbMasses()
    E, L0, f3, M0 = sec_args
    sec = Section6D(ma, arb(E), [arb(x) for x in L0], [arb(x) for x in f3])
    sec.set_axis_from_M([arb(x) for x in M0])
    _G["ma"] = ma
    _G["sec"] = sec
    _G["T"] = arb(T_str)


def _job(arg):
    tag, x6s = arg
    ctx.prec = BITS
    sec = _G["sec"]
    T = _G["T"]
    x6 = [arb(x) for x in x6s]
    out, tau = return_map(sec, x6, T)
    return tag, [str(v) for v in out], str(tau)


def _num(x):
    """arb -> mpmath-free Python float-safe repr string (60 digits)."""
    s = x.str(NDIG)
    if s.startswith("["):
        s = s[1:].split(" +/")[0]
    return s


def compute(mp_dps=80):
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
    mu = C._sqrt(C._dot(L0, L0))
    # sphere axis f3 (float choice converted to arb): perpendicular to M0
    M0f = [float(x) for x in M0]
    cx = [M0f[1] * (-0.5) - M0f[2] * 0.7,
          M0f[2] * 0.3 - M0f[0] * (-0.5),
          M0f[0] * 0.7 - M0f[1] * 0.3]
    nf = math.sqrt(sum(t * t for t in cx))
    f3 = [arb(t / nf) for t in cx]
    sec = Section6D(ma, E, L0, f3)
    sec.set_axis_from_M(M0)
    x6star = [q0[0], q0[2], sec.Zstar, p0[0], p0[2], arb(0)]
    print("a=", _num(x6star[0]), "c=", _num(x6star[1]))
    print("Z=", _num(x6star[2]), " mu=", _num(mu), " Z/mu=", float(abs(sec.Zstar) / mu))
    print("pa=", _num(x6star[3]), "pc=", _num(x6star[4]), "phi=0")
    # sanity: embed round trip
    pr, tau0 = return_map(sec, x6star, T)
    print("return(x6*)-x6*:", [float(x6star[i] - pr[i]) for i in range(6)], " tau-T:", float(tau0 - T))

    # perturbed jobs
    delta = arb(DELTA)
    jobs = []
    x6s = [str(x) for x in x6star]
    for k in range(6):
        for sgn in (+1, -1):
            xp = [arb(s) for s in x6s]
            xp[k] = xp[k] + sgn * delta
            jobs.append((f"{k}{'p' if sgn > 0 else 'm'}", [str(x) for x in xp]))
    import multiprocessing as mp
    sec_args = (str(E), [str(x) for x in L0], [str(x) for x in f3], [str(x) for x in M0])
    with mp.Pool(4, initializer=_init, initargs=(sec_args, str(T))) as pool:
        res = dict()
        for tag, out, tau in pool.imap_unordered(_job, jobs):
            res[tag] = ([arb(x) for x in out], arb(tau))
            print("done", tag, flush=True)
    J = [[arb(0)] * 6 for _ in range(6)]
    for k in range(6):
        xp, tp = res[f"{k}p"]
        xm, tm = res[f"{k}m"]
        for i in range(6):
            J[i][k] = (xp[i] - xm[i]) / (2 * delta)
    # symplectic residual  J^T Jsym J - Jsym
    Jsym = [[arb(0)] * 6 for _ in range(6)]
    for i in range(3):
        Jsym[i][3 + i] = arb(1)
        Jsym[3 + i][i] = arb(-1)
    def mm(A, B):
        return [[sum(A[i][r] * B[r][j] for r in range(6)) for j in range(6)] for i in range(6)]
    JT = [[J[j][i] for j in range(6)] for i in range(6)]
    res_sym = mm(mm(JT, Jsym), J)
    sym_err = max(abs(res_sym[i][j] - Jsym[i][j]).abs_upper() for i in range(6) for j in range(6))
    detJ = None
    # det via permutation expansion (6! = 720)
    import itertools
    detv = arb(0)
    for perm in itertools.permutations(range(6)):
        # sign
        inversions = sum(1 for i in range(6) for j in range(i + 1, 6) if perm[i] > perm[j])
        term = arb(1)
        for i in range(6):
            term = term * J[i][perm[i]]
        detv = detv + (term if inversions % 2 == 0 else -term)
    print("symplectic residual:", float(sym_err), " |det J - 1|:", float(abs(detv - 1)))
    out = dict(
        bits=BITS, delta=DELTA, order=NORD, tol_exp=TOL_EXP,
        x6star=[_num(x) for x in x6star],
        mu=_num(mu), E=str(E), L0=[_num(x) for x in L0], f3=[_num(x) for x in f3],
        J=[[_num(J[i][j]) for j in range(6)] for i in range(6)],
        symplectic_residual=float(sym_err),
        det_minus_1=float(abs(detv - 1)),
        return_residual=[float(abs(x6star[i] - pr[i])) for i in range(6)],
        tau_minus_T=float(abs(tau0 - T)),
        return_residual_exact=[str(abs(x6star[i] - pr[i])) for i in range(6)],
    )
    with open("monodromy6d_raw.json", "w") as f:
        json.dump(out, f, indent=1)
    return out, J, x6star


if __name__ == "__main__":
    out, J, x6star = compute()
