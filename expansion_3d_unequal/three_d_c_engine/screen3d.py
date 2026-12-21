"""Float screening of the Li & Liao (2025) 3D catalogue for certifiable candidates.

For each linearly stable (S) orbit with T < TMAX:
  * 12x12 Jacobi monodromy over [0, T] (DOP853, rtol 1e-12) with analytic
    variational matrix
  * Floquet multipliers: filter the ones near 1; expect 3 elliptic pairs
    exp(+-2*pi*i*alpha); alphas in (0, 1/2]
  * order<=4 non-resonance gaps over k in Z^3, 1<=|k|_1<=4
  * minimum pair distance r_min along the orbit (dense output, 4000 samples)
  * bdot(0) = vz*z0 + (1 + 2/m3)*vx (section orientation; must be > 0)
  * reduced chart state at T/2 vs at t=0 (does the reduced period close at T/2?)
"""
import sys, json, math, re
import numpy as np
from scipy.integrate import solve_ivp
from itertools import product

CAT = "/workspace/three-body-kam/expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt"

def parse_catalogue():
    rows = []
    for line in open(CAT):
        m = re.match(r'\s*O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])\s*$', line)
        if m:
            rows.append(dict(idx=int(m.group(1)), m3=float(m.group(2)),
                             z0=float(m.group(3)), vx=float(m.group(4)), vy=float(m.group(5)),
                             vz=float(m.group(6)), T=float(m.group(7)), S=m.group(8)))
    return rows

def state_from(p, m3):
    z0, vx, vy, vz = p[:4]
    k = 1.0 + 2.0 / m3
    return np.array([-2.0, 0.0, 0.0, 0.0, 0.0, z0, 0.0, 0.0, 2.0 * vz, -k * vx, -k * vy, 0.0])

def rhs_factory(m3):
    m1 = m2 = 1.0
    M = m1 + m2 + m3
    c13 = m2 / (m1 + m2); c23 = m1 / (m1 + m2); yfac = M / (m1 + m2)
    def D(r):
        R2 = r @ r; R = math.sqrt(R2)
        return 3.0 * np.outer(r, r) / (R2 ** 2.5) - np.eye(3) / (R2 ** 1.5)
    def f12(t, y):
        x = y[0:3]; yy = y[3:6]; xd = y[6:9]; yd = y[9:12]
        d13 = c13 * x - yy; d23 = -c23 * x - yy
        ax = -(m1 + m2) * x / np.linalg.norm(x) ** 3 - m3 * d13 / np.linalg.norm(d13) ** 3 + m3 * d23 / np.linalg.norm(d23) ** 3
        ay = yfac * (m1 * d13 / np.linalg.norm(d13) ** 3 + m2 * d23 / np.linalg.norm(d23) ** 3)
        return np.concatenate([xd, yd, ax, ay])
    def jac(y):
        x = y[0:3]; yy = y[3:6]
        d13 = c13 * x - yy; d23 = -c23 * x - yy
        Dx = D(x); D13 = D(d13); D23 = D(d23)
        J = np.zeros((12, 12))
        J[0:3, 6:9] = np.eye(3); J[3:6, 9:12] = np.eye(3)
        # ax = -(m1+m2) g(x) - m3 g(d13) + m3 g(d23), g(r)=r/|r|^3, dg/dr = -D(r)
        J[6:9, 0:3] = (m1 + m2) * Dx + (m3 * c13) * D13 + (m3 * c23) * D23
        J[6:9, 3:6] = (-m3) * D13 + (m3) * D23
        # ay = yfac * (m1 g(d13) + m2 g(d23))
        J[9:12, 0:3] = yfac * ((-m1 * c13) * D13 + (m2 * c23) * D23)
        J[9:12, 3:6] = yfac * (m1 * D13 + m2 * D23)
        return J
    def var(t, z):
        y = z[:12]; Mm = z[12:].reshape(12, 12)
        dM = np.zeros((12, 12))
        dM[0:3, 6:9] = np.eye(3); dM[3:6, 9:12] = np.eye(3)
        dM[6:12, 0:6] = jac(y)[6:12, 0:6]
        return np.concatenate([f12(t, y), (dM @ Mm).ravel()])
    return f12, var

def monodromy(p, m3, rtol=1e-12, dense=False):
    y0 = state_from(p, m3)
    T = p[4]
    f12, var = rhs_factory(m3)
    z0 = np.concatenate([y0, np.eye(12).ravel()])
    s = solve_ivp(var, [0, T], z0, method="DOP853", rtol=rtol, atol=rtol * 1e-2, dense_output=dense)
    return s

def alphas_from_monodromy(Mm):
    ev = np.linalg.eigvals(Mm)
    rest = [e for e in ev if abs(e - 1.0) >= 1e-3]
    # cluster into pairs: take those with positive imaginary part
    up = [e for e in rest if e.imag > 1e-8]
    al = sorted(abs(np.angle(e)) / (2 * np.pi) for e in up)
    mods = [abs(e) for e in rest]
    return al, mods, ev

def nonres_gaps(alphas):
    am = np.array(alphas)
    best_a = 9.0; best_m = 9.0; kbest = None
    for k in product(range(-4, 5), repeat=3):
        s = sum(abs(t) for t in k)
        if s == 0 or s > 4: continue
        v = float(np.dot(k, am))
        da = abs(v - round(v))
        dm = abs(np.exp(2j * np.pi * v) - 1.0)
        if da < best_a: best_a = da; kbest = k
        if dm < best_m: best_m = dm
    return best_a, best_m, kbest

def rmin(s, m3):
    T = s.t[-1]
    ts = np.linspace(0, T, 4000)
    Y = s.sol(ts) if s.sol is not None else None
    dmin = 1e9
    for t in ts:
        y = s.sol(t)[:12]
        x = y[0:3]; yy = y[3:6]
        k = 2.0 / m3
        r1 = yy * 0 + (-x / 2 - yy * m3 / (2 + m3))
        r2 = (x / 2 - yy * m3 / (2 + m3))
        r3 = yy * 2.0 / (2 + m3)
        for (a, b) in ((r1, r2), (r1, r3), (r2, r3)):
            d = np.linalg.norm(a - b)
            if d < dmin: dmin = d
    return dmin

def reduced_chart_at_T2(p, m3):
    """chart coords (a,c,Z?,...) comparison: returns |x|,|y|,b and phi/pa differences
    between t=0 and t=T/2 (rough, from the Jacobi state)."""
    f12, _ = rhs_factory(m3)
    y0 = state_from(p, m3)
    T2 = p[4] / 2.0
    s = solve_ivp(f12, [0, T2], y0, method="DOP853", rtol=1e-12, atol=1e-14)
    yh = s.y[:, -1]
    xh = yh[0:3]; yyh = yh[3:6]
    x0 = y0[0:3]; yy0 = y0[3:6]
    a_h = np.linalg.norm(xh); c_h = np.linalg.norm(yyh); b_h = (xh @ yyh) / a_h
    a_0 = np.linalg.norm(x0); c_0 = np.linalg.norm(yy0)
    # momentum-ish: p_a etc = not directly comparable; return norms
    return dict(a_h=a_h, c_h=c_h, b_h=b_h, a_0=a_0, c_0=c_0,
                dh=float(np.linalg.norm(yh - y0)))

if __name__ == "__main__":
    TMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 15.0
    out = sys.argv[2] if len(sys.argv) > 2 else "screen3d_results.json"
    rows = parse_catalogue()
    sel = [r for r in rows if r["S"] == "S" and r["T"] < TMAX]
    print("S orbits with T <", TMAX, ":", len(sel), flush=True)
    res = []
    for r in sel:
        p = [r["z0"], r["vx"], r["vy"], r["vz"], r["T"]]
        m3 = r["m3"]
        bdot = r["vz"] * r["z0"] + (1.0 + 2.0 / m3) * r["vx"]
        try:
            s = monodromy(p, m3, dense=True)
            Mm = s.y[12:, -1].reshape(12, 12)
            al, mods, ev = alphas_from_monodromy(Mm)
            closure = float(np.linalg.norm(s.y[:12, -1] - state_from(p, m3)))
            d = dict(**r, bdot=float(bdot), alphas=[float(x) for x in al],
                     mods=[float(x) for x in mods], nrest=len(al),
                     closure=closure, rmin=float(rmin(s, m3)))
            if len(al) == 3:
                ga, gm, kb = nonres_gaps(al)
                d["gap_angle"] = ga; d["gap_mult"] = gm; d["kbest"] = kb
                d["elliptic"] = bool(all(abs(m - 1) < 1e-3 for m in mods))
            d.update({k: float(v) for k, v in reduced_chart_at_T2(p, m3).items()})
        except Exception as e:
            d = dict(**r, error=str(e))
        res.append(d)
        print("O%d(%.1f) T=%.2f al=%s mods=%s rmin=%.3f bdot=%.3f gap=%.4g halfdh=%.2e %s" % (
            r["idx"], r["m3"], r["T"], d.get("alphas"), [round(x, 5) for x in d.get("mods", [])],
            d.get("rmin", 0), d.get("bdot", 0), d.get("gap_angle", 0), d.get("dh", -1),
            "OK" if d.get("elliptic") and d.get("bdot", -1) > 0 and d.get("rmin", 0) > 0.05 else ""), flush=True)
    json.dump(res, open(out, "w"), indent=1)
