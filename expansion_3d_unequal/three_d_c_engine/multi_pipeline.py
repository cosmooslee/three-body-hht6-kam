"""Multi-orbit pipeline for additional 3D orbits of Li & Liao (2025)
in the SO(3)-reduced 8D chart (general masses m1=m2=1, m3 in {0.4,0.6,1.4,1.6,2.0}).

Subcommands (run from anywhere):
  screen        -- already done (screen3d.py / screen_half.py / select_candidates.py)
  refine  TAG   -- 400-bit Gauss-Newton refinement of the S-fixed periodic orbit
  frame   TAG   -- build the 8D chart frame (f3 optimized) and x6*, y8*
  plan    TAG   -- plan of validated steps (N=40, M=44 tail, Hmax=1/128)
  build   TAG   -- validated local-jet cache with the C engine (_fast8d)
  regress TAG   -- rebuild with C engine and compare against pilot cache (O9)

Each orbit lives in  orbits/<TAG>/{refined.json,frame.json,plan.json,
cache.p*.jsonl,plan_ckpt.json}
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "three_d_pilot"
for q in (str(HERE), str(PILOT)):
    if q not in sys.path:
        sys.path.insert(0, q)

from flint import arb, acb, ctx, fmpq, arb_mat  # noqa: E402
from fractions import Fraction  # noqa: E402


def fq(x):
    x = str(x)
    if "/" in x:
        return fmpq(x)
    f = Fraction(x)
    return fmpq(f.numerator, f.denominator)

import chart3d as C  # noqa: E402
import chart8d as C8  # noqa: E402
import valid8d as V8  # noqa: E402
import local8d as L8  # noqa: E402
import local8d_fast as LF  # noqa: E402
import fast8d as F8  # noqa: E402
import section8d as S8  # noqa: E402
from section6d import Section6D  # noqa: E402
from monodromy6d import ArbMasses  # noqa: E402
from taylor3d import TaylorStep  # noqa: E402

ORB_ROOT = HERE / "orbits"

# orbit registry: tag -> catalogue data + optimized frame f3 (body-frame coords)
TAGMAP = {
    "o2_m06": dict(idx=2, m3="0.6", printed=["0", "", "", "", ""]),
}

def load_registry(path=None):
    """orbits/registry.json: {tag: {idx, m3, printed, f3_raw, ...}}"""
    pth = Path(path) if path else ORB_ROOT / "registry.json"
    return json.loads(Path(pth).read_text())

def odir(tag):
    d = ORB_ROOT / tag
    d.mkdir(parents=True, exist_ok=True)
    return d

# ------------------------------------------------------------------ refin/12D
BITS_REF = 400
NDIG = 110
NORD = 100
TOL_EXP = -120
HMAX_REF = 0.08


def state_from_params(p, m3):
    z0, vx, vy, vz = p[0], p[1], p[2], p[3]
    k = 1 + 2 / m3
    x = [arb(-2), arb(0), arb(0)]
    y = [arb(0), arb(0), z0]
    xd = [arb(0), arb(0), 2 * vz]
    yd = [-k * vx, -k * vy, arb(0)]
    return x + y + xd + yd


def rv_from_jacobi12(y, m3):
    x, yy, xd, yd = y[:3], y[3:6], y[6:9], y[9:12]
    c = m3 / (2 + m3)
    c3 = 2 / (2 + m3)
    r1 = [x[i] / 2 - c * yy[i] for i in range(3)]
    r2 = [-x[i] / 2 - c * yy[i] for i in range(3)]
    r3 = [c3 * yy[i] for i in range(3)]
    v1 = [xd[i] / 2 - c * yd[i] for i in range(3)]
    v2 = [-xd[i] / 2 - c * yd[i] for i in range(3)]
    v3 = [c3 * yd[i] for i in range(3)]
    return (r1, r2, r3), (v1, v2, v3)


def integrate_to(y0, t_end, m3, N=NORD, tol_exp=TOL_EXP, hmax=HMAX_REF):
    tol = arb(10) ** tol_exp
    m = (arb(1), arb(1), m3)
    t = arb(0)
    y = list(y0)
    steps = 0
    while t < t_end:
        S = TaylorStep(y, N, m)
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
    return y, steps


def _fixS(y, m3):
    r, v = rv_from_jacobi12(y, m3)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    c = [r[0][i] - Rz(r[1])[i] for i in range(3)]
    c += [v[0][i] + Rz(v[1])[i] for i in range(3)]
    return c


def _all_fixS(y, m3):
    r, v = rv_from_jacobi12(y, m3)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    return ([r[0][i] - Rz(r[1])[i] for i in range(3)]
            + [v[0][i] + Rz(v[1])[i] for i in range(3)]
            + [r[2][0], r[2][1], v[2][2]])


def _res_job(arg):
    strs, m3s, N, tol_exp = arg
    ctx.prec = BITS_REF
    m3 = arb(fq(m3s))
    p = [arb(s) for s in strs]
    y0 = state_from_params(p, m3)
    yh, n = integrate_to(y0, p[4] / 2, m3, N, tol_exp)
    return [str(x) for x in _fixS(yh, m3)], n


def dec(x, digits=NDIG):
    s = x.str(digits)
    if s.startswith("["):
        s = s[1:].split(" +/")[0]
    return s


def refine_cmd(tag, iters=10, workers=2):
    import multiprocessing as mp
    reg = load_registry()
    meta = reg[tag]
    m3s = meta["m3"]
    d = odir(tag)
    ctx.prec = BITS_REF
    m3 = arb(fq(m3s))
    ckf = d / "refined_ckpt.json"
    if ckf.exists():
        cc = json.loads(ckf.read_text())
        p = [arb(s) for s in cc["p"]]
        hist = cc.get("hist", [])
        print(f"[{tag}] refine resume, hist={hist}", flush=True)
    else:
        p = [arb(s) for s in meta["printed"]]
        hist = []
    h = arb(10) ** (-50)
    _t0 = time.time()
    pool = mp.Pool(workers)
    try:
        for it in range(iters):
            args = []
            base = [str(x) for x in p]
            args.append((base, m3s, NORD, TOL_EXP))
            for k in range(5):
                pp = [arb(s) for s in base]
                pp[k] = pp[k] + h
                args.append(([str(x) for x in pp], m3s, NORD, TOL_EXP))
            outs = pool.map(_res_job, args)
            F = [arb(x) for x in outs[0][0]]
            n = outs[0][1]
            f = max(abs(x) for x in F)
            hist.append(float(f))
            ckf.write_text(json.dumps(dict(p=[str(x) for x in p], hist=hist)))
            print(f"[{tag}] iter {it}: |F|={float(f):.3e} steps={n} t={time.time()-_t0:.0f}s", flush=True)
            if f < arb(10) ** (-70):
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
            ckf.write_text(json.dumps(dict(p=[str(x) for x in p], hist=hist)))
    finally:
        pool.close()
    z0, vx, vy, vz, T = p
    y0 = state_from_params(p, m3)
    # invariants first; write refined.json before the (slow) verification integrates
    r, v = rv_from_jacobi12(y0, m3)
    abs2 = lambda a: a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
    Tkin = (abs2(v[0]) + abs2(v[1]) + abs2(v[2])) / 2
    U = (1 / arb(2)
         + 1 / ((r[0][0] - r[2][0]) ** 2 + (r[0][1] - r[2][1]) ** 2 + (r[0][2] - r[2][2]) ** 2).sqrt()
         + 1 / ((r[1][0] - r[2][0]) ** 2 + (r[1][1] - r[2][1]) ** 2 + (r[1][2] - r[2][2]) ** 2).sqrt())
    E = Tkin - U
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    L = [cross(r[0], v[0])[i] + cross(r[1], v[1])[i] + cross(r[2], v[2])[i] for i in range(3)]
    mu = (L[0] * L[0] + L[1] * L[1] + arb(L[2].abs_upper()) ** 2).sqrt()
    print(f"[{tag}] refined z0={dec(z0,30)} T={dec(T,30)}")
    out = dict(
        source=f"Li & Liao 2025 arXiv:2508.08568 O_{meta['idx']}({m3s}) m3={m3s}",
        bits=BITS_REF, digits=NDIG, order=NORD, tol_exp=TOL_EXP,
        masses=[1, 1, m3s], printed=meta["printed"],
        refined={k: dec(v) for k, v in zip(("z0", "vx", "vy", "vz", "T"), p)},
        E=dec(E, 60), L=[dec(l, 60) for l in L], absL=dec(mu, 60),
        hist=hist,
    )
    (d / "refined.json").write_text(json.dumps(out, indent=1))
    if ckf.exists():
        ckf.unlink()
    print(f"[{tag}] wrote", d / "refined.json")
    return out


def verify_refined_cmd(tag, part="all"):
    reg = load_registry(); meta = reg[tag]; m3s = meta["m3"]; d = odir(tag)
    ctx.prec = BITS_REF
    m3 = arb(fq(m3s))
    rd = json.loads((d / "refined.json").read_text())
    p = [arb(rd["refined"][k]) for k in ("z0", "vx", "vy", "vz", "T")]
    out = {}
    if part in ("half", "all"):
        y0 = state_from_params(p, m3)
        yh, nh = integrate_to(y0, p[4] / 2, m3)
        Fh = _all_fixS(yh, m3)
        out["fixS_all9_half"] = [float(x) for x in Fh]
        out["steps_half"] = nh
        print(f"[{tag}] |Fix(S) all 9| at T/2 =", out["fixS_all9_half"], flush=True)
    if part in ("full", "all"):
        y0 = state_from_params(p, m3)
        yT, nT = integrate_to(y0, p[4], m3)
        out["closure"] = float(max(abs(yT[i] - y0[i]) for i in range(12)))
        out["steps_full"] = nT
        print(f"[{tag}] closure |y(T)-y(0)| = {out['closure']:.3e}", flush=True)
    rd.update(out)
    (d / "refined.json").write_text(json.dumps(rd, indent=1))
    return out


# ------------------------------------------------------------------ frame
def build_frame(tag, verbose=True):
    reg = load_registry()
    meta = reg[tag]
    m3s = meta["m3"]
    d = odir(tag)
    rd = json.loads((d / "refined.json").read_text())
    ctx.prec = 200
    m3 = arb(fq(m3s))
    ma = ArbMasses(1, 1, m3)
    p = [arb(rd["refined"][k]) for k in ("z0", "vx", "vy", "vz", "T")]
    T = p[4]
    y0 = state_from_params(p, m3)
    q0, p0, M0 = C.chart_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    E = C.H(q0, p0, M0, ma)
    r, v = C.rv_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    ms = (ma.m1, ma.m2, ma.m3)
    L0 = [sum(ms[i] * C._cross(r[i], v[i])[k] for i in range(3)) for k in range(3)]
    mu = C._sqrt(C._dot(L0, L0))
    f3raw = [arb(s) for s in meta["f3_raw"]]
    sec = Section6D(ma, E, L0, f3raw)
    sec.set_axis_from_M(M0)
    fr = C8.Frame8(ma, sec.mu, sec.f1, sec.f2, sec.f3)
    x6star = [q0[0], q0[2], sec.Zstar, p0[0], p0[2], arb(0)]
    y8star = S8.embed8(x6star, fr, E)
    Z0, phi0 = sec.Zphi_of(M0)
    y8chart = [q0[0], q0[1], q0[2], p0[0], p0[1], p0[2], Z0, phi0]
    dev = max((abs(a - b).abs_upper() for a, b in zip(y8star, y8chart)), key=lambda x: float(x))
    Hstar = C8.H8(y8star, fr)
    bdot0 = C8.vecfield8_direct(y8star, fr)[1]
    if verbose:
        print(f"[{tag}] mu={float(sec.mu):.6f} E={float(E):.6f} Zstar={float(sec.Zstar):.6f} "
              f"(|Z|/mu={float(abs(sec.Zstar)/sec.mu):.3f})")
        print(f"[{tag}] |y8star - chart(y0)|={float(dev):.3e}  H8-E={float(abs(Hstar-E)):.3e}  bdot0={float(bdot0):.4f}")
        print(f"[{tag}] x6star =", [str(x.str(25)) for x in x6star])
    data = dict(
        tag=tag, idx=meta["idx"], m3=m3s, printed=meta["printed"],
        f3_raw=meta["f3_raw"],
        f1=[str(x.str(80)) for x in fr.f1], f2=[str(x.str(80)) for x in fr.f2],
        f3=[str(x.str(80)) for x in fr.f3],
        mu=str(sec.mu.str(80)), E=str(E.str(80)), L0=[str(x.str(80)) for x in L0],
        T=str(T.str(110)), x6star=[str(x.str(80)) for x in x6star],
        y8star=[str(x.str(80)) for x in y8star],
        check=dict(dev_y8=float(dev), H8_minus_E=float(abs(Hstar - E)), bdot0=float(bdot0)),
    )
    (d / "frame.json").write_text(json.dumps(data, indent=1))
    return data


def load_frame_g(tag, bits=200):
    """Rebuild the frame deterministically from refined.json + f3_raw."""
    reg = load_registry()
    meta = reg[tag]
    m3s = meta["m3"]
    d = odir(tag)
    rd = json.loads((d / "refined.json").read_text())
    ctx.prec = bits
    m3 = arb(fq(m3s))
    ma = ArbMasses(1, 1, m3)
    p = [arb(rd["refined"][k]) for k in ("z0", "vx", "vy", "vz", "T")]
    T = p[4]
    y0 = state_from_params(p, m3)
    q0, p0, M0 = C.chart_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    E = C.H(q0, p0, M0, ma)
    r, v = C.rv_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    ms = (ma.m1, ma.m2, ma.m3)
    L0 = [sum(ms[i] * C._cross(r[i], v[i])[k] for i in range(3)) for k in range(3)]
    mu = C._sqrt(C._dot(L0, L0))
    f3raw = [arb(s) for s in meta["f3_raw"]]
    sec = Section6D(ma, E, L0, f3raw)
    sec.set_axis_from_M(M0)
    fr = C8.Frame8(ma, sec.mu, sec.f1, sec.f2, sec.f3)
    x6star = [q0[0], q0[2], sec.Zstar, p0[0], p0[2], arb(0)]
    y8star = S8.embed8(x6star, fr, E)
    return dict(fr=fr, ma=ma, E=E, L0=L0, mu=sec.mu, T=T, y0=y0, sec=sec,
               x6star=x6star, y8star=y8star, m3=m3)


# ------------------------------------------------------------------ plan
PLAN_BITS = 200
PLAN_N = 40
PLAN_M = 44
PLAN_SPACE = arb("2e-5")
PLAN_WIDTH = arb("1e-80")
PLAN_HMAX = arb(fmpq(1, 128))
PLAN_RDISC = arb("0.01")
PLAN_TOL_STR = os.environ.get("MULTI_PLAN_TOL", "1e-30")
PLAN_TOL = arb(PLAN_TOL_STR)


def _plan_ckpt_path(tag):
    return odir(tag) / "plan_ckpt.json"


def _plan_path(tag):
    return odir(tag) / "plan.json"


def tail_from_E(c17, E, h, R, N, M):
    h = arb(h).abs_upper()
    R = arb(R).abs_upper()
    best = arb(0)
    for i in range(8):
        ci = c17[i]
        s = E[i] * (h / R) ** M
        for n in range(N, M):
            s = s + ci[n].abs_upper() * h ** n
        best = max(best, s.abs_upper())
    return best


def plan_cmd(tag, budget=260.0):
    t0 = time.time()
    d = odir(tag)
    F = load_frame_g(tag, PLAN_BITS)
    fr, T, x6star, y8s = F["fr"], F["T"], F["x6star"], F["y8star"]
    frp = F8.fr_packed(fr)
    target = (T - arb("1e-12")).mid()
    ck = _plan_ckpt_path(tag)
    if ck.exists():
        c = json.loads(ck.read_text())
        steps = c["steps"]
        p = [arb(fq(s)) for s in c["p"]]
        t = arb(fq(c["t"])).mid()
        print(f"[{tag}] resumed at step {len(steps)} t={float(t):.4f}", flush=True)
    else:
        steps = []
        p = [v.mid() for v in y8s]
        t = arb(0)
    while t < target:
        if time.time() - t0 > budget:
            ck.write_text(json.dumps(dict(steps=steps, p=[str(a.fmpq()) for a in p],
                                          t=str(t.fmpq()), T=str(T))))
            print(f"[{tag}] budget reached at step {len(steps)} t={float(t):.4f}", flush=True)
            return None
        X = [a + V8.sym(PLAN_WIDTH) for a in p]
        xbox = V8.complex_box(X, [PLAN_SPACE] * 8, fr)
        c17 = F8.series_ext(xbox, fr, PLAN_M, frp=frp)
        Ruse = None
        Rt = PLAN_RDISC
        Eg = None
        while Rt >= arb("1e-5"):
            Eg, H, L, ok = V8.gronwall_enclose(c17, fr, Rt, PLAN_M)
            if ok:
                Ruse = Rt
                break
            Rt = Rt / 2
        if Ruse is None:
            raise RuntimeError("gronwall failed at t=%s" % float(t))
        hi = min(PLAN_HMAX, arb(Ruse.mid()))

        def tail_ok(hh):
            try:
                b, _, _ = V8.tail_for_step(c17, fr, hh, PLAN_N, PLAN_M)
            except ArithmeticError:
                return False
            return max(v.abs_upper() for v in b) <= PLAN_TOL

        cheap_ok = tail_from_E(c17, Eg, hi, Ruse, PLAN_N, PLAN_M) <= PLAN_TOL
        if cheap_ok and tail_ok(hi):
            h = hi
        else:
            lo = arb(0)
            hh = hi
            for _ in range(60):
                mid = ((lo + hh) / 2).mid()
                if tail_from_E(c17, Eg, mid, Ruse, PLAN_N, PLAN_M) <= PLAN_TOL:
                    lo = mid
                else:
                    hh = mid
            h = lo
            while not tail_ok(h):
                h = (h / 2).mid()
        rem = (target - t).mid()
        if h > rem:
            h = rem
        if h <= 0:
            break
        c40 = F8.series_ext(p, fr, PLAN_N + 10, frp=frp)
        pnext = [v.mid() for v in V8.evaluate_poly([c40[i] for i in range(8)], h, order=PLAN_N + 10)]
        steps.append([[str(a.fmpq()) for a in p], str(h.fmpq())])
        p = pnext
        t = (t + h).mid()
        if len(steps) % 10 == 0:
            ck.write_text(json.dumps(dict(steps=steps, p=[str(a.fmpq()) for a in p],
                                          t=str(t.fmpq()), T=str(T))))
        if len(steps) % 25 == 0:
            print(f"[{tag}] step {len(steps)} t={float(t):.4f} h={float(h):.5f} elapsed {time.time()-t0:.1f}s", flush=True)
    out = dict(
        ref=f"{tag} Li & Liao 2025", bits=PLAN_BITS, N=PLAN_N, M=PLAN_M,
        space="2e-5", width="1e-80", tol=PLAN_TOL_STR,
        Hmax=float(PLAN_HMAX), R_disc="0.01",
        T=str(T), target=str(target.fmpq()), steps=steps,
        end=[str(a.fmpq()) for a in p],
    )
    _plan_path(tag).write_text(json.dumps(out))
    if ck.exists():
        ck.unlink()
    print(f"[{tag}] plan written: {len(steps)} steps", flush=True)
    return out


# ------------------------------------------------------------------ build
SHARD = 1000


def _plan_header(tag):
    raw = _plan_path(tag).read_bytes()
    return [hashlib.sha256(raw).hexdigest(), 3]


def _shard_path(tag, k):
    return odir(tag) / f"cache.p{k}.jsonl"


def scan_cache(tag, header):
    done, k = 0, 0
    while True:
        path = _shard_path(tag, k)
        if not path.exists():
            return done, k, 0
        lines = path.read_text().splitlines()
        if not lines or json.loads(lines[0]) != header:
            j = k
            while _shard_path(tag, j).exists():
                _shard_path(tag, j).unlink()
                j += 1
            return done, k, 0
        good = 0
        for line in lines[1:]:
            try:
                json.loads(line)
                good += 1
            except Exception:
                break
        if good < len(lines) - 1 or good < SHARD:
            keep = [json.dumps(header)] + lines[1:good + 1]
            path.write_text("".join(x + "\n" for x in keep))
            return done + good, k, good
        done += good
        k += 1


FR_G = None


def _bw_init(tag):
    global FR_G
    F = load_frame_g(tag, PLAN_BITS)
    FR_G = (F["fr"], F8.fr_packed(F["fr"]))


def _bw_work(job):
    fr, frp = FR_G
    return LF.piece8(job, fr, frp=frp)


def build_cmd(tag, budget=260.0, workers=2, deg=3):
    import multiprocessing as mp
    start = time.perf_counter()
    raw = _plan_path(tag).read_bytes()
    p = json.loads(raw)
    header = [hashlib.sha256(raw).hexdigest(), deg]
    done, k, in_shard = scan_cache(tag, header)
    if done:
        print(f"[{tag}] resume after {done} cached steps (shard {k}, {in_shard} lines)", flush=True)
    jobs = [(i, [s[0], s[1]], p["bits"], p["N"], p["width"], p["space"], deg)
            for i, s in enumerate(p["steps"])][done:]
    if not jobs:
        print(f"[{tag}] complete {done}", flush=True)
        return True
    f = None
    if in_shard:
        f = open(_shard_path(tag, k), "a")
    pool = mp.Pool(workers, initializer=_bw_init, initargs=(tag,))
    n_new = 0
    try:
        it = pool.imap(_bw_work, jobs, 1)
        for j, result in enumerate(it, done + 1):
            if f is None:
                if in_shard == 0:
                    with open(_shard_path(tag, k), "w") as h:
                        h.write(json.dumps(header) + "\n")
                f = open(_shard_path(tag, k), "a")
            print(json.dumps(result, default=int), file=f)
            f.flush()
            in_shard += 1
            n_new += 1
            if in_shard >= SHARD:
                f.close()
                f = None
                k += 1
                in_shard = 0
            if j % 25 == 0:
                print(f"[{tag}] step {j} / {done + len(jobs)}  {time.perf_counter()-start:.1f}s", flush=True)
            if budget is not None and time.perf_counter() - start > budget:
                print(f"[{tag}] budget reached at step {j}", flush=True)
                pool.terminate()
                break
    finally:
        if f is not None:
            f.close()
        try:
            pool.terminate(); pool.join()
        except Exception:
            pass
    done2, _, _ = scan_cache(tag, header)
    print(f"[{tag}] built +{n_new}; cache now {done2}/{len(p['steps'])} in {time.perf_counter()-start:.1f}s", flush=True)
    return done2 >= len(p["steps"])


if __name__ == "__main__":
    cmd = sys.argv[1]
    tag = sys.argv[2] if len(sys.argv) > 2 else None
    if cmd == "refine":
        refine_cmd(tag)
    elif cmd == "verifyrefined":
        verify_refined_cmd(tag, sys.argv[3] if len(sys.argv) > 3 else "all")
    elif cmd == "frame":
        build_frame(tag)
    elif cmd == "plan":
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 260.0
        plan_cmd(tag, budget)
    elif cmd == "build":
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 260.0
        workers = int(sys.argv[4]) if len(sys.argv) > 4 else 2
        build_cmd(tag, budget, workers=workers)
    else:
        raise SystemExit("unknown cmd " + cmd)
