"""Float feasibility pilot for the 3D spatial three-body catalogue of
Li & Liao (2025, arXiv:2508.08568).

Initial configuration:  r1=(-1,0,0), r2=(1,0,0), r3=(0,0,z0),
                        v1=(vx,vy,vz), v2=(vx,vy,-vz), v3=(-2vx/m3,-2vy/m3,0), m1=m2=1.
We (i) refine the printed 15-digit initial condition by Newton shooting in
double precision, (ii) compute the 12x12 monodromy over the period T and its
Floquet multipliers, and (iii) report the minimum pair distance along the orbit.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import sys, json

def make_rhs(m):
    def rhs(t, y):
        r = y[:9].reshape(3, 3); v = y[9:].reshape(3, 3)
        a = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                if i != j:
                    d = r[j] - r[i]; R = np.linalg.norm(d)
                    a[i] += m[j] * d / R**3
        return np.concatenate([v.ravel(), a.ravel()])
    return rhs

def state_from(z0, vx, vy, vz, m):
    r0 = np.array([[-1., 0, 0], [1., 0, 0], [0., 0, z0]])
    v0 = np.array([[vx, vy, vz], [vx, vy, -vz], [-2*vx/m[2], -2*vy/m[2], 0.]])
    return np.concatenate([r0.ravel(), v0.ravel()])

def residual(p, m, rhs):
    z0, vx, vy, vz, T = p
    y0 = state_from(z0, vx, vy, vz, m)
    s = solve_ivp(rhs, [0, T], y0, method='DOP853', rtol=1e-12, atol=1e-14)
    return s.y[:, -1] - y0

def monodromy(p, m, rtol=1e-12):
    z0, vx, vy, vz, T = p
    y0 = state_from(z0, vx, vy, vz, m)
    rhs = make_rhs(m)
    def var(t, z):
        y = z[:18]; M = z[18:].reshape(18, 18)
        r = y[:9].reshape(3, 3); v = y[9:].reshape(3, 3)
        a = np.zeros((3, 3)); J = np.zeros((9, 9))
        for i in range(3):
            for j in range(3):
                if i != j:
                    d = r[j] - r[i]; R = np.linalg.norm(d)
                    a[i] += m[j] * d / R**3
                    B = m[j] * (np.eye(3) / R**3 - 3 * np.outer(d, d) / R**5)
                    J[3*i:3*i+3, 3*j:3*j+3] += B
                    J[3*i:3*i+3, 3*i:3*i+3] -= B
        dM = np.zeros((18, 18)); dM[:9, 9:] = np.eye(9); dM[9:, :9] = J
        return np.concatenate([v.ravel(), a.ravel(), (dM @ M).ravel()])
    s = solve_ivp(var, [0, T], np.concatenate([y0, np.eye(18).ravel()]),
                  method='DOP853', rtol=rtol, atol=rtol*1e-2, dense_output=True)
    return s.y[:18, -1], s.y[18:, -1].reshape(18, 18), s

def min_distance(s, m):
    # dense grid from dense_output
    ts = np.linspace(0, s.t[-1], 4000)
    dmin = 1e9; who = None
    for t in ts:
        r = s.sol(t)[:9].reshape(3, 3)
        for i in range(3):
            for j in range(i+1, 3):
                dd = np.linalg.norm(r[i]-r[j])
                if dd < dmin: dmin = dd; who = (i, j, t)
    return dmin, who

if __name__ == "__main__":
    z0, vx, vy, vz, T = map(float, sys.argv[1:6])
    m3 = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
    m = np.array([1.0, 1.0, m3])
    rhs = make_rhs(m)
    res = least_squares(residual, [z0, vx, vy, vz, T], args=(m, rhs), xtol=1e-15, ftol=1e-15, gtol=1e-15)
    print("refined", res.x, "res", np.linalg.norm(res.fun))
    yT, M, s = monodromy(res.x, m)
    ev = np.linalg.eigvals(M)
    print("Floquet multipliers (18D monodromy):")
    for e in sorted(ev, key=lambda z: (round(abs(z), 6), np.angle(z))):
        print(f"  {e.real:+.8f}{e.imag:+.8f}j  |{abs(e):.8f}|  arg/2pi={np.angle(e)/(2*np.pi):+.6f}")
    d, who = min_distance(s, m)
    print("min pair distance %.5f between %s at t=%.4f" % (d, who[:2], who[2]))
    # angular momentum and energy
    y0 = state_from(*res.x[:4], m)
    r0 = y0[:9].reshape(3, 3); v0 = y0[9:].reshape(3, 3)
    L = sum(m[i] * np.cross(r0[i], v0[i]) for i in range(3))
    E = 0.5 * sum(m[i] * np.dot(v0[i], v0[i]) for i in range(3)) - sum(
        m[i]*m[j]/np.linalg.norm(r0[i]-r0[j]) for i in range(3) for j in range(i+1, 3))
    print("L =", L, "|L| =", np.linalg.norm(L), "E =", E, "T =", res.x[4])
