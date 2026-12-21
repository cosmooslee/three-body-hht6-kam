"""Full screening of extended half-period hits (T >= 15): match select_candidates.py.

For each half-hit orbit:
  * 12x12 Jacobi monodromy over [0,T] (DOP853 rtol 1e-12, dense)
  * Floquet alphas / multipliers, closure, r_min, nonresonance gaps (order<=4)
  * optimal sphere cap f3: minimize max_t |M_body(t).f3| / mu  -> cmin
Writes screen_ext_candidates.json (same schema as candidates.json + half probe).
"""
import sys, json, time
from multiprocessing import Pool
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import screen3d as S, screen_half as SH

IN = sys.argv[1] if len(sys.argv) > 1 else "screen_ext_probe_15_40.json"
OUT = sys.argv[2] if len(sys.argv) > 2 else "screen_ext_candidates.json"
NW = int(sys.argv[3]) if len(sys.argv) > 3 else 2


def M_curve(r, nsamp=800):
    p = [r["z0"], r["vx"], r["vy"], r["vz"], r["T"]]
    m3 = r["m3"]
    f12, _ = S.rhs_factory(m3)
    y0 = S.state_from(p, m3)
    s = solve_ivp(f12, [0, p[4]], y0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    ts = np.linspace(0, p[4], nsamp)
    out = []
    for t in ts:
        q, pv, M = SH.chart_float(s.sol(t)[:12], m3)
        out.append(M / np.linalg.norm(M))
    return np.array(out)


def best_cap(P):
    def obj(x):
        f = np.array([np.cos(x[0]) * np.cos(x[1]), np.cos(x[0]) * np.sin(x[1]), np.sin(x[0])])
        return np.max(np.abs(P @ f))
    best = None
    rng = np.random.default_rng(0)
    for _ in range(24):
        x0 = np.array([rng.uniform(-1.5, 1.5), rng.uniform(0, 2 * np.pi)])
        res = minimize(obj, x0, method="Nelder-Mead",
                       options=dict(xatol=1e-10, fatol=1e-12, maxiter=2000))
        if best is None or res.fun < best.fun:
            best = res
    return float(best.fun), best.x


def job(r):
    t0 = time.time()
    p = [r["z0"], r["vx"], r["vy"], r["vz"], r["T"]]
    m3 = r["m3"]
    bdot = r["vz"] * r["z0"] + (1.0 + 2.0 / m3) * r["vx"]
    try:
        s = S.monodromy(p, m3, dense=True)
        Mm = s.y[12:, -1].reshape(12, 12)
        al, mods, ev = S.alphas_from_monodromy(Mm)
        closure = float(np.linalg.norm(s.y[:12, -1] - S.state_from(p, m3)))
        d = dict(idx=r["idx"], m3=m3, z0=r["z0"], vx=r["vx"], vy=r["vy"], vz=r["vz"],
                 T=r["T"], S=r["S"], bdot=float(bdot), alphas=[float(x) for x in al],
                 mods=[float(x) for x in mods], nrest=len(al), closure=closure,
                 rmin=float(S.rmin(s, m3)), dq=r.get("dq"), dp=r.get("dp"), dMrel=r.get("dMrel"))
        if len(al) == 3:
            ga, gm, kb = S.nonres_gaps(al)
            d["gap_angle"] = ga
            d["gap_mult"] = gm
            d["kbest"] = kb
            d["elliptic"] = bool(all(abs(m - 1) < 1e-3 for m in mods))
        P = M_curve(r)
        P2 = np.vstack([P, -P])
        cmin, x = best_cap(P2)
        d["cmin"] = cmin
        d["f3"] = [float(np.cos(x[0]) * np.cos(x[1])),
                   float(np.cos(x[0]) * np.sin(x[1])), float(np.sin(x[0]))]
        d["seconds"] = time.time() - t0
        return d
    except Exception as e:
        return dict(idx=r["idx"], m3=m3, T=r["T"], error=str(e))


if __name__ == "__main__":
    hits = [r for r in json.load(open(IN)) if r.get("half_ok")]
    print("half hits:", len(hits), flush=True)
    t0 = time.time()
    rows = []
    with Pool(NW) as p:
        for d in p.imap_unordered(job, hits, 1):
            rows.append(d)
            print("O%d(%.1f) T=%.3f elliptic=%s gap=%s rmin=%.3f cmin=%s mods=%s" % (
                d["idx"], d["m3"], d["T"], d.get("elliptic"),
                ("%.4g" % d["gap_angle"]) if "gap_angle" in d else "NA",
                d.get("rmin", -1), ("%.3f" % d["cmin"]) if "cmin" in d else "NA",
                [round(x, 4) for x in d.get("mods", [])]), flush=True)
    rows.sort(key=lambda d: (d["T"], d["m3"]))
    json.dump(rows, open(OUT, "w"), indent=1)
    print("done %.1fs wrote %s" % (time.time() - t0, OUT))
    print("\n%-12s %7s %8s %8s %8s %10s %s" % ("orbit", "T", "cmin", "gap", "rmin", "bdot", "flags"))
    for d in rows:
        if d.get("elliptic") and d.get("gap_angle", 0) > 0.004 and d.get("rmin", 0) > 0.045 and d.get("cmin", 9) < 1:
            print("CAND O%d(%.1f) T=%.3f cmin=%.3f gap=%.5f rmin=%.3f al=%s" % (
                d["idx"], d["m3"], d["T"], d["cmin"], d["gap_angle"], d["rmin"],
                [round(a, 4) for a in d["alphas"]]))
