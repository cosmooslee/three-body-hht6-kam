#!/usr/bin/env python3
"""Independent 20D Cartesian / 16D velocity-chart verification of stages 1-3 for
candidate C4 (idx4) fv=(1,1,1,1.4) (the certified asymmetric 5-body relative periodic
orbit; stage 1-3 previously certified by cert_idx_candidate.py / cert_adapt_idx.py /
cert_stage23_idx.py, which this script does NOT import).

Shares no code with the producer modules (nb5u_arb, asym_cert_arb, asymcert,
cert_adapt_idx, cert_stage23_idx, nb5u_float, asym2):
  * flow written in the full 20-dimensional Cartesian frame (q1..q5, v1..v5)
    with unequal masses and all 10 Newtonian pair forces;
  * Taylor coefficients with flint's acb_series (Picard iteration);
  * a-posteriori step enclosure (defect + Cauchy tail + Gronwall) re-derived;
  * variational matrix propagated by its own series recurrence;
  * 16D velocity chart (x_i = q_i - q_5, v_i = v_i) linear maps derived from COM=0;
  * 18D Krawczyk check (14 G rows + 4 gauge rows, box r=5e-22) with the same
    reference data (cert_setup_c4.json: yref/fref/gref/wvec, drop=[13,14];
    producer's asym system, run_asym_cert.py / asym_cert_arb.py);
  * stage 2: 16x16 velocity-chart monodromy enclosure, symplectic defect,
    reduction to 12x12 (independent re-implementation), Cayley-S positive
    definiteness + Gershgorin disks -> 6 elliptic pairs, alpha intervals;
  * stage 3: 1288 integer vectors 1<=|k|_1<=4, contains_integer test.

Usage:
  python3 indep5u_c4.py stage1  [--budget S] [--fresh]
  python3 indep5u_c4.py stage23 [--budget S] [--fresh]
Outputs: indep5u_c4_stage1.json, indep5u_c4_stage23.json,
         indep5u_c4_frame{1,23}.json (checkpoints)
"""
from __future__ import annotations
import argparse, json, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np
from flint import arb, acb, acb_series, ctx, arb_mat, acb_mat, fmpq

HERE = Path(__file__).resolve().parent
BITS = 235
ctx.prec = BITS
M_ORD = 40
H_STEP = arb(1) / 20
N = 5
NV = 20
R1 = "5e-22"
R2 = "1e-34"
IDX = 4


# ---------------------------------------------------------------- data
def load_masses():
    rec = [r for r in json.loads((HERE / "candidate_stars.json").read_text()) if r["idx"] == IDX][0]
    fr = [Fraction(str(float(x))).limit_denominator(10**11) for x in rec["mp"]]
    mq = [fmpq(f.numerator, f.denominator) for f in fr] + [fmpq(1)]
    return [arb(q) for q in mq]


def load_u():
    return [fmpq(s) for s in json.loads((HERE / "u_asym_arb.json").read_text())["u"]]


MASS = load_masses()          # arb list length 5 (m1..m4, m5)
MASSF = [float(x.mid()) for x in MASS]


# ---------------------------------------------------------------- maps
def build_maps():
    """F20 (20x16): 16D velocity chart -> 20D COM Cartesian (linear);
       T16 (16x20): 20D -> 16D velocity chart (x_i = q_i - q5, v_i = v_i)."""
    m = MASS
    mtot = sum(m, arb(0))
    # ordering 20D: qx[0..4], qy[5..9], vx[10..14], vy[15..19]
    # ordering 16D: x1x,x1y,...,x4x,x4y (0..7), v1x,v1y,...,v4x,v4y (8..15)
    F = [[arb(0)] * 16 for _ in range(20)]
    for ax_off, comp in ((0, 0), (5, 1)):
        for i in range(5):
            for j in range(4):
                c = -m[j] / mtot
                if i == j:
                    c = c + 1
                F[ax_off + i][2 * j + comp] = c
    # velocity part: v_i (i<4); v5 = -sum m_j v_j / m5
    for comp in range(2):
        for i in range(4):
            F[10 + comp * 5 + i][8 + 2 * i + comp] = arb(1)
        for j in range(4):
            F[10 + comp * 5 + 4][8 + 2 * j + comp] = -m[j] / m[4]
    T = [[arb(0)] * 20 for _ in range(16)]
    for comp in range(2):
        for i in range(4):
            T[2 * i + comp][5 * comp + i] = arb(1)
            T[2 * i + comp][5 * comp + 4] = arb(-1)
            T[8 + 2 * i + comp][10 + comp * 5 + i] = arb(1)
    return F, T


F20, T16 = build_maps()


def matvec_arb(M, v):
    return [sum((M[i][j] * v[j] for j in range(len(v))), arb(0)) for i in range(len(M))]


# ---------------------------------------------------------------- 20D field
def _inv(s):
    return s.inv() if hasattr(s, "inv") else 1 / s


def _zero(X):
    return X[0] * 0


def field20(Y):
    """Y: list of 20 (arb or acb_series). Ordering qx[0..4], qy[5..9], vx[10..14], vy[15..19]."""
    qx = Y[0:5]; qy = Y[5:10]; vx = Y[10:15]; vy = Y[15:20]
    ax = [None] * 5; ay = [None] * 5
    z0 = _zero(Y)
    for i in range(5):
        sx = z0; sy = z0
        for j in range(5):
            if j == i:
                continue
            dx = qx[j] - qx[i]; dy = qy[j] - qy[i]
            s = dx * dx + dy * dy
            r = s.sqrt()
            w = _inv(r * r * r)
            mj = MASS[j] if not hasattr(Y[0], "coeffs") else acb(MASS[j])
            sx = sx + dx * w * mj
            sy = sy + dy * w * mj
        ax[i] = sx; ay[i] = sy
    return list(vx) + list(vy) + ax + ay


def field20_poly(Ycoef, K):
    old = ctx.cap
    ctx.cap = K
    try:
        Ys = [acb_series(Ycoef[i]) for i in range(NV)]
        FF = field20(Ys)
        return [list(FF[i].coeffs()) + [acb(0)] * K for i in range(NV)]
    finally:
        ctx.cap = old


def _up(x):
    return x.abs_upper()


def picard_series(x0, M):
    old = ctx.cap
    try:
        ctx.cap = M
        x0c = [acb(v) if not isinstance(v, acb) else v for v in x0]
        Y = [acb_series([v]) for v in x0c]
        for it in range(M):
            ctx.cap = min(M, it + 2)
            FF = field20(Y)
            Y = [acb_series([x0c[i]]) + FF[i].integral() for i in range(NV)]
        ctx.cap = M
        out = []
        for i in range(NV):
            cc = list(Y[i].coeffs())
            if len(cc) < M:
                cc = cc + [acb(0)] * (M - len(cc))
            out.append(cc[:M])
        return out
    finally:
        ctx.cap = old


PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]


def box_step(x0, h, M, rho_cands=("1.5", "2", "2.5", "3", "4", "5", "6", "8", "10", "12")):
    h = arb(h)
    coeffs = picard_series(x0, M)
    hp = [arb(1)]
    for k in range(1, M):
        hp.append(hp[-1] * h)
    a = [[coeffs[i][k] * hp[k] for k in range(M)] for i in range(NV)]
    K = M + 6
    pair_poly = []
    for (i, j) in PAIRS:
        dx = [a[0 + i][k] - a[0 + j][k] for k in range(M)]
        dy = [a[5 + i][k] - a[5 + j][k] for k in range(M)]
        pair_poly.append((dx, dy))

    def delta_at(rr):
        out = []
        for (dx, dy) in pair_poly:
            s0 = dx[0] * dx[0] + dy[0] * dy[0]
            dx0 = _up(dx[0]); dy0 = _up(dy[0])
            ddx = _up(dx[1]) * rr
            rp = rr
            for k in range(1, M):
                if k > 1:
                    rp = rp * rr
                    ddx = ddx + _up(dx[k]) * rp
            ddy = _up(dy[1]) * rr
            rp = rr
            for k in range(1, M):
                if k > 1:
                    rp = rp * rr
                    ddy = ddy + _up(dy[k]) * rp
            d = (s0.real.lower() - (ddx * (2 * dx0 + ddx) + ddy * (2 * dy0 + ddy))).upper()
            if not (d > arb("0.2") * s0.real.lower()):
                return None
            out.append(d)
        return out

    best = None
    for rt in rho_cands:
        rr = arb(rt)
        dd = delta_at(rr)
        if dd is None:
            continue
        proxy = max(d ** arb("-1.5") for d in dd) * (rr ** (-K)) / (1 - 1 / rr)
        if best is None or proxy < best[0]:
            best = (proxy, rr, dd)
    if best is None:
        raise ArithmeticError("no collision-free disc")
    _, rho, delta = best
    Fc = field20_poly(a, K)
    A = []
    for i in range(NV):
        acc = arb(0)
        for k in range(K):
            pk = (k + 1) * a[i][k + 1] if k + 1 < M else acb(0)
            acc = acc + _up(acb(h) * Fc[i][k] - pk)
        if i >= 10:
            supd = arb(0)
            comp = 0 if i < 15 else 1
            body = (i - 10) if i < 15 else (i - 15)
            for pi, (b1, b2) in enumerate(PAIRS):
                if body not in (b1, b2):
                    continue
                other = b2 if body == b1 else b1
                dx, dy = pair_poly[pi]
                dd = delta[pi]
                wtail = dd ** arb("-1.5") * (rho ** (-K)) / (1 - 1 / rho)
                if comp == 0:
                    dsup = _up(dx[0]) + sum(_up(dx[k]) * rho ** k for k in range(1, M))
                else:
                    dsup = _up(dy[0]) + sum(_up(dy[k]) * rho ** k for k in range(1, M))
                supd = supd + h * dsup * wtail * MASS[other]
            acc = acc + supd
        A.append(acc)
    L = [[arb(0) for _ in range(NV)] for _ in range(NV)]
    for i in range(5):
        L[i][10 + i] += 1
        L[5 + i][15 + i] += 1
    ws = [d ** arb("-1.5") for d in delta]
    for pi, (b1, b2) in enumerate(PAIRS):
        for (row_body, other) in ((b1, b2), (b2, b1)):
            val = 4 * ws[pi] * MASS[other]
            for cbody in (b1, b2):
                for comp in range(2):
                    r = 10 + comp * 5 + row_body
                    L[r][comp * 5 + cbody] += val
    Aup = [x.abs_upper() for x in A]
    HL = [[h * L[i][j] for j in range(NV)] for i in range(NV)]
    term = [h * Aup[i] for i in range(NV)]
    eps = list(term)
    for _ in range(400):
        nxt = []
        for i in range(NV):
            s = arb(0)
            for j in range(NV):
                if not HL[i][j].is_zero():
                    s = s + HL[i][j] * term[j]
            nxt.append(s.abs_upper())
        term = nxt
        eps = [eps[i] + term[i] for i in range(NV)]
        mx = max(e.abs_upper() for e in eps)
        if mx > 0 and max(t.abs_upper() for t in term) <= mx * arb("1e-100"):
            break
    ok = False
    for _ in range(60):
        es = [e * arb("1.001") + arb("1e-400") for e in eps]
        post = []
        for i in range(NV):
            s = Aup[i]
            for j in range(NV):
                if not HL[i][j].is_zero():
                    s = s + L[i][j] * es[j]
            post.append((h * s).abs_upper())
        if all(post[i] <= es[i] for i in range(NV)):
            ok = True
            eps = es
            break
        eps = [max(es[i], post[i].abs_upper()) for i in range(NV)]
    if not ok:
        raise ArithmeticError("post-fixed point failed")
    Xnext = []
    for i in range(NV):
        val = acb(0)
        for k in range(M):
            val = val + a[i][k]
        rr = val.real
        c = rr.mid()
        Xnext.append(arb(c, (rr - c).abs_upper() + eps[i]))
    return dict(Xnext=Xnext, eps=eps, rho=rho, delta=delta, a=a, A=A, L=L)


def jac_series20(a, K, hh):
    old = ctx.cap
    ctx.cap = K
    try:
        Ys = [acb_series(a[i]) for i in range(NV)]
        qx = Ys[0:5]; qy = Ys[5:10]
        hh = acb(hh)
        J = [[[acb(0)] * K for _ in range(NV)] for _ in range(NV)]
        for i in range(5):
            J[i][10 + i] = [hh] + [acb(0)] * (K - 1)
            J[5 + i][15 + i] = [hh] + [acb(0)] * (K - 1)
        for (b1, b2) in PAIRS:
            dx = qx[b2] - qx[b1]
            dy = qy[b2] - qy[b1]
            s = dx * dx + dy * dy
            r = s.sqrt()
            w = _inv(r * r * r)
            invs = _inv(s)
            Mxx = w * (1 - 3 * dx * dx * invs)
            Mxy = w * (-3 * dx * dy * invs)
            Myy = w * (1 - 3 * dy * dy * invs)
            mats = [[Mxx, Mxy], [Mxy, Myy]]
            for (rb, other) in ((b1, b2), (b2, b1)):
                fac = acb(MASS[other])
                for cr in range(2):
                    row = 10 + cr * 5 + rb
                    for cc in range(2):
                        for (cb, sgn) in ((rb, -1), (other, 1)):
                            col = cc * 5 + cb
                            ser = mats[cr][cc] * fac
                            if sgn < 0:
                                ser = -ser
                            cur = J[row][col]
                            cs = list(ser.coeffs()) + [acb(0)] * K
                            J[row][col] = [cur[k] + hh * cs[k] for k in range(K)]
        return J
    finally:
        ctx.cap = old


def lin_step(st, M, h):
    a = st["a"]; rho = st["rho"]; delta = st["delta"]; eps = st["eps"]
    K = M + 8
    J = jac_series20(a, K, h)
    supJ = arb(0)
    for i in range(NV):
        srow = arb(0)
        for j in range(NV):
            acc = arb(0); rp = arb(1)
            for k in range(K):
                acc = acc + _up(J[i][j][k]) * rp
                rp = rp * rho
            srow = max(srow, acc)
        supJ = max(supJ, srow)
    nz = []
    for r in range(NV):
        row = []
        for l in range(NV):
            if any(not J[r][l][j].is_zero() for j in range(K)):
                row.append((l, [J[r][l][j] for j in range(K)]))
        nz.append(row)
    W = [[[acb(1 if i == j else 0) for j in range(NV)] for i in range(NV)]]
    for k in range(M - 1):
        Wn = [[acb(0)] * NV for _ in range(NV)]
        for j in range(0, min(k, K - 1) + 1):
            Wj = W[k - j]
            for r in range(NV):
                for (l, cfs) in nz[r]:
                    c = cfs[j]
                    if c.is_zero():
                        continue
                    Wl = Wj[l]; Wr = Wn[r]
                    for cc in range(NV):
                        Wr[cc] = Wr[cc] + c * Wl[cc]
        invk = acb(1) / (k + 1)
        for r in range(NV):
            for cc in range(NV):
                Wn[r][cc] = Wn[r][cc] * invk
        W.append(Wn)
    supW = arb(0)
    for r in range(NV):
        for cc in range(NV):
            acc = arb(0); rp = arb(1)
            for k in range(M):
                acc = acc + _up(W[k][r][cc]) * rp
                rp = rp * rho
            supW = max(supW, acc)
    resid = supJ * supW * (rho ** (-(M - 1))) / (1 - 1 / rho)
    # second-derivative bound for unequal masses: 120*(mi+mj) per pair (equal-mass value 120 is a
    # per-pair bound with unit masses; use 120*(m_i+m_j) here -> a factor ~2 on the equal-mass one
    # for our masses ~1e-5, the term is negligible anyway)
    L2 = sum(120 * (MASS[b1] + MASS[b2]) * d ** arb("-2.5") for d, (b1, b2) in zip(delta, PAIRS))
    emax = max(e.abs_upper() for e in eps)
    extra = L2 * emax * supW * h
    denom = 1 - supJ
    if denom <= 0:
        raise ArithmeticError("variational Gronwall fails")
    epsW = (resid + extra) / denom
    Wout = []
    for r in range(NV):
        row = []
        for cc in range(NV):
            val = acb(0)
            for k in range(M):
                val = val + W[k][r][cc]
            rr = val.real
            mid = rr.mid()
            row.append(arb(mid, (rr - mid).abs_upper() + epsW))
        Wout.append(row)
    return Wout, epsW, supJ


def matmul(A, B):
    n, m, p = len(A), len(A[0]), len(B[0])
    return [[sum((A[i][k] * B[k][l] for k in range(m)), arb(0)) for l in range(p)] for i in range(n)]


def absmat(A):
    return [[v.abs_upper() for v in row] for row in A]


def matadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def matsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def midmat(A):
    return [[arb(v.mid()) for v in row] for row in A]


def inv_arb(A):
    n = len(A)
    M = arb_mat(n, n, [A[i][j] for i in range(n) for j in range(n)])
    Mi = M.inv()
    return [[Mi[i, j] for j in range(n)] for i in range(n)]


def eye(n):
    return [[arb(1 if i == j else 0) for j in range(n)] for i in range(n)]


def _pack_arb(x):
    m, e = x.mid().man_exp()
    rm, re = x.rad().man_exp()
    return [int(m), int(e), int(rm), int(re)]


def _unpack_arb(t):
    return arb((t[0], t[1])) + arb(0, arb((t[2], t[3])))


def _pack_mat(A):
    return [[_pack_arb(v) for v in row] for row in A]


def _unpack_mat(A):
    return [[_unpack_arb(v) for v in row] for row in A]


def integrate_frame(m0, U0, e0, T, tag, budget=None, verbose=False):
    """Moving-frame enclosure: m (20 mid), U (20x20 mid fundamental), e (flow over box),
    ec (center enclosure), Erel (relative deviation of the true product from U)."""
    m = [arb(v.mid()) for v in m0]
    U = [[arb(v.mid()) for v in row] for row in U0]
    e = [arb(v) for v in e0]
    ec = [arb(0)] * NV
    Erel = [[arb(0)] * NV for _ in range(NV)]
    tcur = arb(0)
    ckpath = HERE / f"indep5u_c4_frame{tag}.json"
    steps = 0
    Lb_max = 0.0
    h_adapt = H_STEP
    nrej = 0
    H_MIN = arb(1) / 320
    TOL_ACC = arb("1e-29")
    if ckpath.exists():
        ck = json.loads(ckpath.read_text())
        steps = ck["steps"]
        tcur = _unpack_arb(ck["t"])
        m = [_unpack_arb(v) for v in ck["m"]]
        U = _unpack_mat(ck["U"])
        e = [_unpack_arb(v) for v in ck["e"]]
        ec = [_unpack_arb(v) for v in ck["ec"]]
        Erel = _unpack_mat(ck["Erel"])
        Lb_max = float(ck.get("Lb_max", 0.0))
        h_adapt = _unpack_arb(ck["h_adapt"]) if "h_adapt" in ck else H_STEP
        nrej = int(ck.get("nrej", 0))
        if verbose:
            print(f"  resume at step {steps} t={float(tcur):.4f}", flush=True)
    tw0 = time.perf_counter()

    def _save():
        ckpath.write_text(json.dumps(dict(
            steps=steps, t=_pack_arb(tcur), m=[_pack_arb(v) for v in m],
            U=_pack_mat(U), e=[_pack_arb(v) for v in e], ec=[_pack_arb(v) for v in ec],
            Erel=_pack_mat(Erel), Lb_max=Lb_max, h_adapt=_pack_arb(h_adapt), nrej=nrej)))

    T = arb(T)
    while tcur < T:
        rem = T - tcur
        is_adapt = bool(h_adapt <= rem)
        hh = h_adapt if is_adapt else rem
        st = box_step(m, hh, M_ORD)
        r_c = max(ci.rad().abs_upper() for ci in st["Xnext"])
        if r_c > TOL_ACC and hh > H_MIN:
            h_adapt = hh / 2
            nrej += 1
            continue
        W, epsW, supJ = lin_step(st, M_ORD, hh)
        c = st["Xnext"]
        cmid = [arb(ci.mid()) for ci in c]
        V = matmul(W, U)
        Wmid = midmat(V)
        B = inv_arb(Wmid)
        Em = matmul(B, matsub(V, Wmid))
        eabs = absmat(Em)
        BA = absmat(B)
        base = [sum(BA[i][j] for j in range(NV)) * r_c for i in range(NV)]
        enew = []; ecnew = []
        for i in range(NV):
            sb = e[i] + base[i]; sc = base[i]
            for j in range(NV):
                sb = sb + eabs[i][j] * e[j]
                sc = sc + eabs[i][j] * ec[j]
            enew.append(sb); ecnew.append(sc)
        Erel = matadd(matadd(Erel, Em), matmul(Em, Erel))
        U = Wmid; e = enew; ec = ecnew; m = cmid
        tcur = tcur + hh
        steps += 1
        Lb_max = max(Lb_max, float(supJ / hh))
        if is_adapt and h_adapt < H_STEP and r_c < TOL_ACC / 100:
            h_adapt = min(H_STEP, h_adapt * arb("1.5"))
        if verbose and (steps % 50 == 0 or tcur >= T):
            print(f"  step={steps} t={float(tcur):.4f} h={float(hh):.4f} r_c={float(r_c):.2e} "
                  f"ec={float(max(ec)):.2e} e={float(max(e)):.2e} Lb={Lb_max:.3f} rej={nrej}", flush=True)
        if steps % 25 == 0:
            _save()
        if budget is not None and tcur < T and (time.perf_counter() - tw0) > budget:
            _save()
            print(f"  paused at step {steps} t={float(tcur):.4f}", flush=True)
            return dict(paused=True, steps=steps, t=tcur)
    _save()
    return dict(paused=False, steps=steps, t=tcur, m=m, U=U, e=e, ec=ec, Erel=Erel, Lb_max=Lb_max)


# ---------------------------------------------------------------- 16D helpers
def f16(X):
    """velocity-chart 16D field on a list of 16 arb."""
    m = MASS
    x = [[X[2 * i], X[2 * i + 1]] for i in range(4)]
    v = [[X[8 + 2 * i], X[9 + 2 * i]] for i in range(4)]
    P0 = sum(m[i] * v[i][0] for i in range(4))
    P1 = sum(m[i] * v[i][1] for i in range(4))
    out = [None] * 16
    for i in range(4):
        out[2 * i] = v[i][0] + P0 / m[4]
        out[2 * i + 1] = v[i][1] + P1 / m[4]
    for i in range(4):
        r2 = x[i][0] * x[i][0] + x[i][1] * x[i][1]
        w = r2.sqrt()
        w = m[4] / (r2 * w)
        ax = -x[i][0] * w; ay = -x[i][1] * w
        for j in range(4):
            if j == i:
                continue
            dx = x[j][0] - x[i][0]; dy = x[j][1] - x[i][1]
            s = dx * dx + dy * dy
            w2 = m[j] / (s * s.sqrt())
            ax = ax + dx * w2; ay = ay + dy * w2
        out[8 + 2 * i] = ax; out[9 + 2 * i] = ay
    return out


def rot16(ang):
    c = ang.cos(); s = ang.sin()
    rows = []
    for k in range(8):
        r = [arb(0)] * 16
        r[2 * k] = c; r[2 * k + 1] = -s
        rows.append(r)
        r = [arb(0)] * 16
        r[2 * k] = s; r[2 * k + 1] = c
        rows.append(r)
    return rows


def g16(Y):
    out = []
    for k in range(8):
        out.append(-Y[2 * k + 1]); out.append(Y[2 * k])
    return out


# ---------------------------------------------------------------- stage 1
def run_stage1(T_total, u, budget=None):
    r = arb(R1)
    y0 = [arb(x) for x in u[:16]]
    tau = arb(u[16]); delta = arb(u[17])
    m0 = matvec_arb(F20, y0)
    # 16D box radius r -> 20D initial enclosure
    e0 = [sum(abs(F20[i][j]) for j in range(16)) * r for i in range(NV)]
    res = integrate_frame(m0, eye(NV), e0, tau, "1", budget=budget, verbose=True)
    if res.get("paused"):
        return None
    m, U, e, ec, Erel = res["m"], res["U"], res["e"], res["ec"], res["Erel"]
    # Lb (rigorous bound on ||Df||_inf) recorded from supJ/h is printed; compute a safe bound from
    # the step data: use the last-step stats saved in the frame file
    ck = json.loads((HERE / "indep5u_c4_frame1.json").read_text())
    # endpoint 16D enclosures: box (e+ec) for J-related terms, center-only (ec) for E(u)
    m16 = matvec_arb(T16, m)
    re = [e[i] + ec[i] for i in range(NV)]
    r16 = [sum(abs(T16[i][j]) * re[j] for j in range(NV)) for i in range(16)]
    sig16 = [arb(m16[i].mid(), r16[i]) for i in range(16)]
    r16c = [sum(abs(T16[i][j]) * ec[j] for j in range(NV)) for i in range(16)]
    sig16c = [arb(m16[i].mid(), r16c[i]) for i in range(16)]
    Rm = rot16(-delta)
    Phi16 = matvec_arb(Rm, sig16c)
    # G rows at center: G_j = Rot(-delta) Phi_tau(y0)_j - y0_j (center enclosure only,
    # same convention as asym_cert_arb.build_EJ: box dependence goes into J)
    G16 = [Phi16[i] - y0[i] for i in range(16)]
    # setup data
    setup = json.loads((HERE / "cert_setup_c4.json").read_text())
    drop = tuple(setup["drop"])
    rows = [j for j in range(16) if j not in drop]
    u0 = setup["u0"]
    yref = [arb(fmpq(*float(u0[i]).as_integer_ratio())) for i in range(16)]
    fref = [arb(fmpq(*float(x).as_integer_ratio())) for x in setup["fref"]]
    gref = [arb(fmpq(*float(x).as_integer_ratio())) for x in setup["gref"]]
    wvec = [arb(fmpq(*float(x).as_integer_ratio())) for x in setup["wvec"]]
    tau0 = fmpq(*float(u0[16]).as_integer_ratio())

    E = [G16[j] for j in rows]
    E.append(sum(((y0[i] - yref[i]) * fref[i] for i in range(16)), arb(0)))
    E.append(sum(((y0[i] - yref[i]) * gref[i] for i in range(16)), arb(0)))
    E.append(tau - tau0)
    E.append(sum(((y0[i] - yref[i]) * wvec[i] for i in range(16)), arb(0)))

    # ---- J over the box ------------------------------------------------------
    # M20 over box: U (I + Erel), inflated for box variation r*Lb*rowmax
    # Lb: rigorous row-sum bound on ||Df||_inf along the orbit box, from the per-step
    # variational series bound supJ/h accumulated during the validated integration
    Lb = float(ck.get("Lb_max", 8.0))
    Menc = matmul(U, matadd(eye(NV), Erel))
    rowmax = max(sum(Menc[i][j].abs_upper() for j in range(NV)) for i in range(NV))
    vinfl = r * arb(Lb) * rowmax
    Menc = [[arb(Menc[i][j].mid(), Menc[i][j].rad() + vinfl) for j in range(NV)] for i in range(NV)]
    A16 = matmul(matmul(T16, Menc), F20)              # 16x16
    Rmb = rot16(-(delta + arb(0, r)))
    Arot = matmul(Rmb, A16)
    for i in range(16):
        Arot[i][i] = Arot[i][i] - 1
    # tau column: Rm * f16(endpoint ball)
    fb = f16(sig16)
    Fmax = max(f.abs_upper() for f in fb)
    fb = [arb(f.mid(), f.rad() + r * arb(Lb) * Fmax) for f in fb]
    Rf = matvec_arb(Rm, fb)
    # delta column: -g(Rm * Phi_box)
    Phi_b = matvec_arb(Rm, sig16)
    gb = g16(Phi_b)
    gb = [arb(g.mid(), g.rad() + r * Fmax) for g in gb]
    Jrows = []
    for j in rows:
        Jrows.append(Arot[j] + [Rf[j], -gb[j]])
    Jrows.append(fref + [arb(0), arb(0)])
    Jrows.append(gref + [arb(0), arb(0)])
    Jrows.append([arb(0)] * 16 + [arb(1), arb(0)])
    Jrows.append(wvec + [arb(0), arb(0)])

    JM = np.array([[float(Jrows[i][j].mid()) for j in range(18)] for i in range(18)])
    Cn = np.linalg.inv(JM)
    nrmE = []
    for i in range(18):
        rs = arb(0)
        for k in range(18):
            s = arb(0)
            for j in range(18):
                s = s + arb(fmpq(*float(Cn[i, j]).as_integer_ratio())) * Jrows[j][k]
            d = (arb(1) if i == k else arb(0)) - s
            rs = rs + d.abs_upper()
        nrmE.append(rs)
    normE = max(float(x) for x in nrmE)
    CE = []
    for i in range(18):
        s = arb(0)
        for j in range(18):
            s = s + arb(fmpq(*float(Cn[i, j]).as_integer_ratio())) * E[j]
        CE.append(s)
    ce_up = [float(x.abs_upper()) for x in CE]
    u_arb = [arb(x) for x in u]
    inside = True
    K_lo = []; K_hi = []
    for i in range(18):
        rad = nrmE[i] * r
        ki = u_arb[i] - CE[i]
        lo = ki.lower() - rad
        hi = ki.upper() + rad
        K_lo.append(lo); K_hi.append(hi)
        ok_i = (lo > (u_arb[i] - r).upper()) and (hi < (u_arb[i] + r).lower())
        inside = inside and bool(ok_i)
    ratio_bound = [ce_up[i] / float(r) + float(nrmE[i]) for i in range(18)]
    new_r = float(max(max(float(K_hi[i].mid() - u_arb[i].mid()), float(u_arb[i].mid() - K_lo[i].mid()))
                      for i in range(18)))
    out = dict(
        orbit="C4 (idx4) fv=(1,1,1,1.4) asymmetric 5-body relative periodic orbit",
        method=f"independent 20D Cartesian validated Taylor (acb_series Picard, M={M_ORD}, h=1/20, {BITS} bit)",
        box_radius=R1, steps=res["steps"],
        E_abs_upper=[float(x.abs_upper()) for x in E],
        E=[str(x) for x in E],
        normE=normE, rows=[float(x) for x in nrmE], CE_upper=ce_up,
        ratio_bound_max=max(ratio_bound), inside=bool(inside),
        new_r=new_r,
        K_ratio_upper=[float((max(abs(K_lo[i] - u_arb[i]), abs(K_hi[i] - u_arb[i])) / r)) for i in range(18)],
        C_norm_cond=float(np.linalg.cond(JM)),
        verdict=("PASS" if (inside and normE < 1) else "FAIL"),
    )
    return out


# ---------------------------------------------------------------- stage 2/3
def acb_from_arb(x):
    return acb(arb(x), arb(0))


def mparb(x):
    """arb -> mpmath via decimal string of midpoint"""
    import mpmath as mp
    s = str(x.mid())
    t = s.split(" +/- ")[0].strip("[]")
    return mp.mpf(t)


def run_stage23(T_total, u, budget=None):
    import mpmath as mp
    mp.mp.dps = 80
    r = arb(R2)
    y0 = [arb(x) for x in u[:16]]
    tau = arb(u[16]); delta = arb(u[17])
    m0 = matvec_arb(F20, y0)
    e0 = [sum(abs(F20[i][j]) for j in range(16)) * r for i in range(NV)]
    res = integrate_frame(m0, eye(NV), e0, tau, "23", budget=budget, verbose=True)
    if res.get("paused"):
        return None
    m, U, e, ec, Erel = res["m"], res["U"], res["e"], res["ec"], res["Erel"]
    M20 = matmul(U, matadd(eye(NV), Erel))
    M16 = matmul(matmul(T16, M20), F20)
    Rm = rot16(-delta)
    R16 = matmul(Rm, M16)
    # Omega16 in velocity chart (x,v): blocks [[0, diag(m)],[-diag(m),0]] per pair
    Om16 = [[arb(0)] * 16 for _ in range(16)]
    for i in range(4):
        for c in range(2):
            a_ = 2 * i + c; b_ = 8 + 2 * i + c
            Om16[a_][b_] = MASS[i]; Om16[b_][a_] = -MASS[i]
    RT = [[R16[j][i] for j in range(16)] for i in range(16)]
    symp = matsub(matmul(matmul(RT, Om16), R16), Om16)
    symp_ok = all(symp[i][j].contains(0) for i in range(16) for j in range(16))
    symp_max = float(max(symp[i][j].abs_upper() for i in range(16) for j in range(16)))

    # ---- data at y0: dH, dL, f, g -------------------------------------------
    fv = f16(y0)
    x = [[y0[2 * i], y0[2 * i + 1]] for i in range(4)]
    v = [[y0[8 + 2 * i], y0[9 + 2 * i]] for i in range(4)]
    P0 = sum(MASS[i] * v[i][0] for i in range(4)); P1 = sum(MASS[i] * v[i][1] for i in range(4))
    v5 = [-P0 / MASS[4], -P1 / MASS[4]]
    acc = [[fv[8 + 2 * i], fv[9 + 2 * i]] for i in range(4)]
    dH = [arb(0)] * 16; dL = [arb(0)] * 16
    for i in range(4):
        dH[2 * i] = -MASS[i] * acc[i][0]; dH[2 * i + 1] = -MASS[i] * acc[i][1]
        dH[8 + 2 * i] = MASS[i] * (v[i][0] - v5[0]); dH[9 + 2 * i] = MASS[i] * (v[i][1] - v5[1])
        dL[2 * i] = MASS[i] * v[i][1]; dL[2 * i + 1] = -MASS[i] * v[i][0]
        dL[8 + 2 * i] = -MASS[i] * x[i][1]; dL[9 + 2 * i] = MASS[i] * x[i][0]
    A2 = [dH, dL]
    G2 = [[sum((A2[a][k] * A2[b][k] for k in range(16)), arb(0)) for b in range(2)] for a in range(2)]
    det2 = G2[0][0] * G2[1][1] - G2[0][1] * G2[1][0]
    inv2 = [[G2[1][1] / det2, -G2[0][1] / det2], [-G2[0][1] / det2, G2[0][0] / det2]]
    A2f = np.array([[float(a.mid()) for a in A2[0]], [float(a.mid()) for a in A2[1]]])
    _, sv2, Vt2 = np.linalg.svd(A2f)
    B0n = Vt2[2:].T
    B0 = [[arb(fmpq(*float(B0n[i, j]).as_integer_ratio())) for j in range(14)] for i in range(16)]
    # Pproj = I16 - A2^T inv2 A2
    Pp = eye(16)
    for i in range(16):
        for j in range(16):
            s = sum((A2[a][i] * inv2[a][b] * A2[b][j] for a in range(2) for b in range(2)), arb(0))
            Pp[i][j] = Pp[i][j] - s
    B = matmul(Pp, B0)                    # 16x14
    BT = [[B[j][i] for j in range(16)] for i in range(14)]
    G14 = matmul(BT, B)
    G14i = inv_arb(G14)
    FG = [[fv[i] if jj == 0 else g16(y0)[i] for jj in range(2)] for i in range(16)]
    Phi = matmul(matmul(G14i, BT), FG)    # 14x2
    # Q0: complement of Phi in R^14 (float SVD)
    Phif = np.array([[float(Phi[i][j].mid()) for j in range(2)] for i in range(14)])
    Uf, Sf, Vtf = np.linalg.svd(Phif, full_matrices=True)
    Q0n = Uf[:, 2:]
    Q0 = [[arb(fmpq(*float(Q0n[i, j]).as_integer_ratio())) for j in range(12)] for i in range(14)]
    PhiT = [[Phi[i][a] for i in range(14)] for a in range(2)]   # 2x14
    PtP = matmul(PhiT, Phi)                                     # 2x2
    PtPi = inv_arb(PtP)
    Pp14 = eye(14)
    Pp14 = matsub(Pp14, matmul(matmul(Phi, PtPi), PhiT))
    Q = matmul(Pp14, Q0)                  # 14x12
    T14 = [[Phi[i][a] if a < 2 else Q[i][a - 2] for a in range(14)] for i in range(14)]
    T14i = inv_arb(T14)
    GBt = matmul(G14i, BT)                # 14x16
    CG = matmul(T14i, GBt)                # 14x16
    Cint = [CG[a + 2] for a in range(12)] # 12x16
    BT14 = matmul(B, T14)                 # 16x14
    Dint = [[BT14[i][a + 2] for a in range(12)] for i in range(16)]
    R12 = matmul(matmul(Cint, R16), Dint)
    CD = matmul(Cint, Dint)
    cd_ok = all((CD[i][j] - (arb(1) if i == j else arb(0))).contains(0) for i in range(12) for j in range(12))
    TTi = matmul(T14, T14i)
    tt_ok = all((TTi[i][j] - (arb(1) if i == j else arb(0))).contains(0) for i in range(14) for j in range(14))
    # Omega12 = D^T Om16 D (skew symmetrized)
    Om12raw = matmul(matmul([[Dint[k][i] for k in range(16)] for i in range(12)], Om16), Dint)
    Om12 = [[arb(0)] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(i + 1, 12):
            Om12[i][j] = Om12raw[i][j]
            Om12[j][i] = -Om12raw[i][j]
    R12T = [[R12[j][i] for j in range(12)] for i in range(12)]
    sd12 = matsub(matmul(matmul(R12T, Om12), R12), Om12)
    sd12_ok = all(sd12[i][j].contains(0) for i in range(12) for j in range(12))
    sd12_max = float(max(sd12[i][j].abs_upper() for i in range(12) for j in range(12)))

    # ---- fixed rational block eigenbasis P via mpmath -----------------------
    Rmid = mp.matrix(12, 12)
    for i in range(12):
        for j in range(12):
            Rmid[i, j] = mparb(R12[i][j])
    Ee, ER = mp.eig(Rmid, left=False, right=True)
    angles = [float(mp.arg(e)) for e in Ee]
    order = sorted(range(12), key=lambda k: angles[k])
    Es = [Ee[k] for k in order]
    Vs = mp.matrix(12, 12)
    for col, k in enumerate(order):
        for row in range(12):
            Vs[row, col] = ER[row, k]
    used = [False] * 12
    pairs = []
    for j in range(12):
        if used[j]:
            continue
        best = min((k for k in range(12) if k != j and not used[k]),
                   key=lambda k: abs(mp.arg(Es[k]) + mp.arg(Es[j])))
        a_, b_ = (j, best) if mp.arg(Es[j]) > 0 else (best, j)
        used[a_] = used[b_] = True
        pairs.append((a_, b_))
    pairs = sorted(pairs, key=lambda pr: float(mp.arg(Es[pr[0]])))
    cols = []
    for (a_, b_) in pairs:
        nrm = mp.sqrt(sum(abs(Vs[row, a_]) ** 2 for row in range(12)))
        vv = [Vs[row, a_] / nrm for row in range(12)]
        cols.append([vv[row].real for row in range(12)])
        cols.append([vv[row].imag for row in range(12)])
    Pmp = mp.matrix(12, 12)
    for c_ in range(12):
        for row in range(12):
            Pmp[row, c_] = cols[c_][row]
    Pinv_mp = Pmp ** -1

    def arb_of_mp(v_):
        fr = Fraction(str(v_))
        return arb(fmpq(fr.numerator, fr.denominator))
    Pa = [[arb_of_mp(Pmp[i, j]) for j in range(12)] for i in range(12)]
    Pai = [[arb_of_mp(Pinv_mp[i, j]) for j in range(12)] for i in range(12)]
    Bblk = matmul(matmul(Pai, R12), Pa)
    OmP_int = matmul(matmul([[Pa[k][i] for k in range(12)] for i in range(12)], Om12), Pa)
    OmP = [[arb(0)] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(i + 1, 12):
            OmP[i][j] = OmP_int[i][j]; OmP[j][i] = -OmP_int[i][j]
    Bblk_w = float(max(Bblk[i][j].rad().abs_upper() for i in range(12) for j in range(12)))

    # Cayley-S
    I12 = eye(12)
    print('R12 width max', float(max(R12[i][j].rad().abs_upper() for i in range(12) for j in range(12))), flush=True)
    print('Bblk width max', Bblk_w, 'Bblk abs max', float(max(abs(Bblk[i][j]) for i in range(12) for j in range(12))), flush=True)
    print('Bblk diag', [float(Bblk[i][i].mid()) for i in range(12)], flush=True)
    BplusI = [[Bblk[i][j] + I12[i][j] for j in range(12)] for i in range(12)]
    BpIi = inv_arb(BplusI)
    BpI_prod = matmul(BplusI, BpIi)
    bp_ok = all((BpI_prod[i][j] - I12[i][j]).contains(0) for i in range(12) for j in range(12))
    Cb = matmul(matsub(Bblk, I12), BpIi)
    Sb_raw = matmul(OmP, Cb)
    Ssym = [[arb(0)] * 12 for _ in range(12)]
    sym_ok = True
    for i in range(12):
        Ssym[i][i] = Sb_raw[i][i]
        for j in range(i + 1, 12):
            a_ = Sb_raw[i][j]; b_ = Sb_raw[j][i]
            if not a_.overlaps(b_):
                sym_ok = False
                inter = arb(0)
            else:
                inter = a_.intersection(b_)
            Ssym[i][j] = inter; Ssym[j][i] = inter
    dscale = []
    for i in range(12):
        midv = mparb(Ssym[i][i])
        dscale.append(arb_of_mp(1 / mp.sqrt(midv)))
    dd = []
    ok_pos = True
    for i in range(12):
        aii = dscale[i] * Ssym[i][i] * dscale[i]
        soff = arb(0)
        for j in range(12):
            if j != i:
                soff = soff + (dscale[i] * Ssym[i][j] * dscale[j]).abs_upper()
        margin = aii.lower() - soff
        dd.append(dict(i=i, margin=float(margin.mid()), margin_pos=bool(margin > 0)))
        ok_pos = ok_pos and bool(margin > 0)
    S_pd = bool(sym_ok and ok_pos)

    # Gershgorin disks (complex block diagonalisation, mpmath)
    Sm_mp = mp.matrix(12, 12); Sinv_mp = mp.matrix(12, 12)
    for jb in range(6):
        i0 = 2 * jb
        a0 = mparb(Bblk[i0][i0]); b0 = mparb(Bblk[i0][i0 + 1])
        c0 = mparb(Bblk[i0 + 1][i0]); d0 = mparb(Bblk[i0 + 1][i0 + 1])
        tr = (a0 + d0) / 2
        disc = ((a0 - d0) / 2) ** 2 + b0 * c0
        if disc < 0:
            sq = mp.mpc(0, mp.sqrt(-disc))
        else:
            sq = mp.mpf(mp.sqrt(disc))
        lam1 = tr + sq; lam2 = tr - sq
        if abs(b0) >= abs(c0):
            v1 = [b0, lam1 - a0]
        else:
            v1 = [lam1 - d0, c0]
        n1 = mp.sqrt(abs(v1[0]) ** 2 + abs(v1[1]) ** 2)
        v1 = [v1[0] / n1, v1[1] / n1]
        v2 = [mp.conj(v1[0]), mp.conj(v1[1])]
        S2 = mp.matrix([[v1[0], v2[0]], [v1[1], v2[1]]])
        S2i = S2 ** -1
        for r_ in range(2):
            for cc in range(2):
                Sm_mp[i0 + r_, i0 + cc] = S2[r_, cc]
                Sinv_mp[i0 + r_, i0 + cc] = S2i[r_, cc]

    def acb_mp(z):
        return acb(arb_of_mp(mp.re(z)), arb_of_mp(mp.im(z)))
    Vc = acb_mat(12, 12, [acb_mp(Sm_mp[i, j]) for i in range(12) for j in range(12)])
    Vi = acb_mat(12, 12, [acb_mp(Sinv_mp[i, j]) for i in range(12) for j in range(12)])
    Bc = Vi * acb_mat(12, 12, [acb(Bblk[i][j]) for i in range(12) for j in range(12)]) * Vc
    disks = []
    for j in range(12):
        zc = Bc[j, j]
        zc_mid = acb(zc.real.mid(), zc.imag.mid())
        rad = (zc - zc_mid).abs_upper()
        for k in range(12):
            if k != j:
                rad = rad + Bc[j, k].abs_upper()
        disks.append(dict(j=j, re=zc.real.mid(), im=zc.imag.mid(), rad=rad))
    ok_disj = True
    min_ratio = float("inf")
    for i in range(12):
        for j in range(i + 1, 12):
            dx_ = float(disks[i]["re"] - disks[j]["re"]); dy_ = float(disks[i]["im"] - disks[j]["im"])
            d2 = dx_ * dx_ + dy_ * dy_
            rs = float(disks[i]["rad"] + disks[j]["rad"])
            if not (d2 > rs * rs):
                ok_disj = False
            else:
                min_ratio = min(min_ratio, float((arb(d2).sqrt() / arb(rs)).lower()))
    rep = []
    for dsk in disks:
        re_pt = arb(float(dsk["re"].mid()))
        im_pt = arb(float(dsk["im"].mid()))
        th = arb.atan2(im_pt, re_pt)
        mod = (re_pt * re_pt + im_pt * im_pt).sqrt()
        dev = (mod - 1).abs_upper()
        dlt = arb.pi() / 2 * (dsk["rad"] + dev)
        lo = th - dlt; hi = th + dlt
        rep.append(dict(j=dsk["j"], center=[float(dsk["re"].mid()), float(dsk["im"].mid())],
                        rad=float(dsk["rad"]), theta_lo=str(lo), theta_hi=str(hi),
                        theta_mid=float(th.mid()), theta_rad=float(dlt.abs_upper())))
    pos = sorted([r_ for r_ in rep if r_["theta_mid"] > 0], key=lambda z: z["theta_mid"])
    alphas = []
    for r_ in pos:
        al = arb(r_["theta_lo"]) / (2 * arb.pi())
        ah = arb(r_["theta_hi"]) / (2 * arb.pi())
        alphas.append((al, ah))
    alpha_float = [float(((a_ + b_) / 2).mid()) for (a_, b_) in alphas]
    # ---- stage 3 ------------------------------------------------------------
    import itertools
    reson = []
    worst = None
    nk = 0
    if len(alphas) == 6:
        for k in itertools.product(range(-4, 5), repeat=6):
            s1 = sum(abs(q) for q in k)
            if s1 < 1 or s1 > 4:
                continue
            nk += 1
            val = arb(0); hw = arb(0)
            for i in range(6):
                if k[i]:
                    val += k[i] * (alphas[i][0] + alphas[i][1]) / 2
                    hw += abs(k[i]) * ((alphas[i][1] - alphas[i][0]) / 2).abs_upper()
            valw = arb(val.mid(), val.rad().abs_upper() + hw.abs_upper())
            if valw.contains_integer():
                reson.append(list(k))
            vf = float(valw.mid()); rad = float((valw - valw.mid()).abs_upper())
            m_near = round(vf); dist = abs(vf - m_near)
            if worst is None or dist - rad < worst[0]:
                worst = (dist - rad, dist, rad, list(k), int(m_near))
    out = dict(
        orbit="C4 (idx4) fv=(1,1,1,1.4) asymmetric 5-body relative periodic orbit",
        method=f"independent 20D Cartesian validated Taylor + 16D chart (M={M_ORD}, h=1/20, {BITS} bit)",
        box_radius=R2, steps=res["steps"],
        M16_width_max=float(max(M16[i][j].rad().abs_upper() for i in range(16) for j in range(16))),
        R16_width_max=float(max(R16[i][j].rad().abs_upper() for i in range(16) for j in range(16))),
        symplectic16_contains_zero=bool(symp_ok), symplectic16_max=symp_max,
        R12_width_max=float(max(R12[i][j].rad().abs_upper() for i in range(12) for j in range(12))),
        C_D_contains_I=bool(cd_ok), T_Tinv_contains_I=bool(tt_ok),
        symplectic12_contains_zero=bool(sd12_ok), symplectic12_max=sd12_max,
        Bblk_width_max=Bblk_w, BplusI_inv_contains_I=bool(bp_ok),
        S_sym_intersection_ok=bool(sym_ok),
        S_positive_definite=bool(S_pd), S_margins=dd,
        disks_disjoint=bool(ok_disj), disk_min_separation_ratio_lower=min_ratio if ok_disj else None,
        n_positive=len(pos), n_alphas=len(alphas),
        alpha_intervals=[[str(a_), str(b_)] for (a_, b_) in alphas],
        alpha_float=alpha_float,
        n_k_tested=nk, stage3_resonant_ks=reson, stage3_nonresonant_order4=bool(len(reson) == 0),
        stage3_worst=dict(gap=worst[0], dist=worst[1], rad=worst[2], k=worst[3], m=worst[4]) if worst else None,
        verdict_stage2=("PASS" if (S_pd and ok_disj and len(pos) == 6) else "FAIL"),
        verdict_stage3=("PASS" if len(reson) == 0 else "FAIL"),
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["stage1", "stage23"])
    ap.add_argument("--budget", type=float, default=None)
    args = ap.parse_args()
    u = load_u()
    T_total = arb(u[16])
    if args.which == "stage1":
        out = run_stage1(T_total, u, budget=args.budget)
        fp = HERE / "indep5u_c4_stage1.json"
    else:
        out = run_stage23(T_total, u, budget=args.budget)
        fp = HERE / "indep5u_c4_stage23.json"
    if out is not None:
        fp.write_text(json.dumps(out, indent=1))
        print(json.dumps(out, indent=1)[:4000])
    else:
        print("paused (resume by running again)")


if __name__ == "__main__":
    main()
