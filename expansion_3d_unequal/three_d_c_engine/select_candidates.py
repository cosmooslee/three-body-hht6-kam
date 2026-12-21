"""For the half-period hits: compute the optimal sphere frame f3 (minimal
c = max_t |M_body(t).f3| / mu), plus stability/resonance data from screen15."""
import json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import screen3d as S, screen_half as SH

hits = json.load(open("half_hits.json"))
scr = {(d["idx"], d["m3"]): d for d in json.load(open("screen15.json"))}

def M_curve(r, nsamp=800):
    p=[r["z0"],r["vx"],r["vy"],r["vz"],r["T"]]; m3=r["m3"]
    f12,_=S.rhs_factory(m3); y0=S.state_from(p,m3)
    s=solve_ivp(f12,[0,p[4]],y0,method="DOP853",rtol=1e-12,atol=1e-14,dense_output=True)
    ts=np.linspace(0,p[4],nsamp)
    out=[]
    for t in ts:
        q,pv,M=SH.chart_float(s.sol(t)[:12],m3)
        out.append(M/np.linalg.norm(M))
    return np.array(out)

def best_cap(P):
    # minimize max_t |f.p| over unit f ; P already includes +- points
    def obj(x):
        f=np.array([np.cos(x[0])*np.cos(x[1]), np.cos(x[0])*np.sin(x[1]), np.sin(x[0])])
        return np.max(np.abs(P@f))
    best=None
    rng=np.random.default_rng(0)
    for _ in range(24):
        x0=np.array([rng.uniform(-1.5,1.5), rng.uniform(0,2*np.pi)])
        res=minimize(obj,x0,method="Nelder-Mead",options=dict(xatol=1e-10,fatol=1e-12,maxiter=2000))
        if best is None or res.fun<best.fun: best=res
    return float(best.fun), best.x

rows=[]
for h in hits:
    r=h; key=(h["idx"],h["m3"])
    P=M_curve(r)
    P2=np.vstack([P,-P])
    cmin, x=best_cap(P2)
    f3=[float(np.cos(x[0])*np.cos(x[1])), float(np.cos(x[0])*np.sin(x[1])), float(np.sin(x[0]))]
    d=scr.get(key,{})
    rows.append(dict(idx=r["idx"], m3=r["m3"], T=r["T"], cmin=cmin, f3=f3,
                     alphas=d.get("alphas"), gap=d.get("gap_angle"), rmin=d.get("rmin"),
                     bdot=d.get("bdot"), mods=d.get("mods")))
rows.sort(key=lambda d:(d["cmin"]>0.95, d["T"]))
for d in rows:
    print("O%d(%.1f) T=%6.3f cmin=%.3f gap=%.5f rmin=%.3f bdot=%.2f al=%s" % (
        d["idx"], d["m3"], d["T"], d["cmin"], d["gap"], d["rmin"], d["bdot"],
        [round(a,4) for a in (d["alphas"] or [])]))
json.dump(rows, open("candidates.json","w"), indent=1)
