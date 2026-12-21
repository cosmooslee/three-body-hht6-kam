"""Cross-validation of the SO(3)-reduced 8D (9D Poisson, |M|=mu leaf) system
against the Cartesian 18D equations, at random 3D states with L != 0.

Checks
  1. RHS-level: d/dt (q,p,M) obtained by complex-step differentiating the
     chart map along the Cartesian 18D vector field  vs  reduced_rhs(q,p,M).
  2. Trajectory-level: integrate the 18D Cartesian ODE and the reduced
     (q,p,M,R) ODE from the same state for several time units and compare
     positions, velocities, energy and angular momentum.
  3. Integral-level: H(q,p,M) == Cartesian energy, |M| == |L|, R M == L,
     H and |M| conserved along the reduced flow.
"""
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

from reduced3d import (
    Masses, M111, jacobi_from_cart, jacobi_rhs, chart_from_cartesian,
    cartesian_from_chart, reduced_rhs, hamiltonian, energy_cartesian,
    angular_momentum_cartesian, inertia, beta_vec, shape_metric,
)

DEG = np.pi / 180.0


def cart_rhs_18(t, y, m):
    r = y[:9].reshape(3, 3)
    v = y[9:].reshape(3, 3)
    a = np.zeros((3, 3))
    ms = (m.m1, m.m2, m.m3)
    for i in range(3):
        for j in range(3):
            if i != j:
                d = r[j] - r[i]
                a[i] += ms[j] * d / (np.dot(d, d) ** 1.5)
    return np.concatenate([v.ravel(), a.ravel()])


def chart_complex(r, v, m):
    """chart map (q,p,M) with analytic (complex-safe) operations."""
    x = r[0] - r[1]
    y = r[2] - (m.m1 * r[0] + m.m2 * r[1]) / (m.m1 + m.m2)
    xd = v[0] - v[1]
    yd = v[2] - (m.m1 * v[0] + m.m2 * v[1]) / (m.m1 + m.m2)
    a = np.sqrt(np.dot(x, x))
    e1 = x / a
    b = np.dot(x, y) / a
    yp = y - b * e1
    c = np.sqrt(np.dot(yp, yp))
    e2 = yp / c
    e3 = np.cross(e1, e2)
    R = np.column_stack([e1, e2, e3])
    u = R.T @ xd
    w = R.T @ yd
    q = np.array([a, b, c])
    p = np.array([m.mu12 * u[0], m.mu3 * w[0], m.mu3 * w[1]])
    M = np.array([
        m.mu3 * c * w[2],
        -m.mu12 * a * u[2] - m.mu3 * b * w[2],
        m.mu12 * a * u[1] + m.mu3 * (b * w[1] - c * w[0]),
    ])
    return q, p, M


def rhs_level_error(r, v, m):
    q, p, M, R = chart_from_cartesian(r, v, m)
    qd, pd, Md, _ = reduced_rhs(q, p, M, m)
    # directional complex-step derivative along the Cartesian field
    f = cart_rhs_18(0.0, np.concatenate([r.ravel(), v.ravel()]), m)
    fr = f[:9].reshape(3, 3)
    fv = f[9:].reshape(3, 3)
    h = 1e-30
    qc, pc, Mc = chart_complex(r + 1j * h * fr, v + 1j * h * fv, m)
    dq = qc.imag / h
    dp = pc.imag / h
    dM = Mc.imag / h
    err = max(np.max(np.abs(dq - qd)), np.max(np.abs(dp - pd)), np.max(np.abs(dM - Md)))
    scale = max(1.0, np.max(np.abs(qd)), np.max(np.abs(pd)), np.max(np.abs(Md)))
    return err / scale, err


def reduced_ext_rhs(t, z, m):
    y = z[:9]
    R = z[9:].reshape(3, 3)
    q, p, M = y[:3], y[3:6], y[6:9]
    qd, pd, Md, om = reduced_rhs(q, p, M, m)
    W = np.array([[0.0, -om[2], om[1]], [om[2], 0.0, -om[0]], [-om[1], om[0], 0.0]])
    return np.concatenate([qd, pd, Md, (R @ W).ravel()])


def trajectory_check(seed, m, T=8.0, mass_tag=""):
    rng = np.random.default_rng(seed)
    # random non-collinear 3D state with COM = 0, moderate separation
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

    q, p, M, R = chart_from_cartesian(r, v, m)
    # -- consistency of static map
    Hc = energy_cartesian(r, v, m)
    Hr = hamiltonian(q, p, M, m)
    Lc = angular_momentum_cartesian(r, v, m)
    r2, v2 = cartesian_from_chart(q, p, M, R, m)
    maps_err = max(np.max(np.abs(r2 - r)), np.max(np.abs(v2 - v)))
    cons = dict(
        H_diff=abs(Hc - Hr), L_diff=np.linalg.norm(R @ M - Lc),
        Mnorm_diff=abs(np.linalg.norm(M) - np.linalg.norm(Lc)), map_err=maps_err,
    )

    rhs_err, rhs_abs = rhs_level_error(r, v, m)

    y0 = np.concatenate([r.ravel(), v.ravel()])
    sol_c = solve_ivp(cart_rhs_18, [0, T], y0, args=(m,), method="DOP853",
                      rtol=2.3e-14, atol=1e-16, dense_output=True)
    z0 = np.concatenate([q, p, M, R.ravel()])
    sol_r = solve_ivp(reduced_ext_rhs, [0, T], z0, args=(m,), method="DOP853",
                      rtol=2.3e-14, atol=1e-16, dense_output=True)

    ts = np.linspace(0, T, 401)
    dr = dv = 0.0
    dH = 0.0
    dL = 0.0
    for t in ts:
        yc = sol_c.sol(t)
        zr = sol_r.sol(t)
        rc = yc[:9].reshape(3, 3)
        vc = yc[9:].reshape(3, 3)
        qr, pr, Mr, Rr = zr[:3], zr[3:6], zr[6:9], zr[9:].reshape(3, 3)
        rr, vr = cartesian_from_chart(qr, pr, Mr, Rr, m)
        dr = max(dr, np.max(np.abs(rr - rc)))
        dv = max(dv, np.max(np.abs(vr - vc)))
        dH = max(dH, abs(hamiltonian(qr, pr, Mr, m) - energy_cartesian(rc, vc, m)))
        dL = max(dL, np.linalg.norm(Rr @ Mr - angular_momentum_cartesian(rc, vc, m)))
    return dict(
        seed=int(seed), tag=mass_tag, T=T,
        rhs_rel=float(rhs_err), rhs_abs=float(rhs_abs), **{k: float(x) for k, x in cons.items()},
        traj_dr=float(dr), traj_dv=float(dv), traj_dH=float(dH), traj_dL=float(dL),
        r0=r.tolist(), v0=v.tolist(),
    )


if __name__ == "__main__":
    out = []
    cases = [(M111, "111"), (Masses(1.0, 1.0, 0.5), "1105"), (Masses(1.0, 2.0, 1.3), "1213")]
    for m, tag in cases:
        for seed in (1, 2, 3):
            res = trajectory_check(seed, m, T=0.5, mass_tag=tag)
            out.append(res)
            print(
                f"[{tag} seed {seed}] rhs_rel={res['rhs_rel']:.2e}  "
                f"H={res['H_diff']:.1e} L={res['L_diff']:.1e} |M|-|L|={res['Mnorm_diff']:.1e} "
                f"map={res['map_err']:.1e}  traj dr={res['traj_dr']:.2e} dv={res['traj_dv']:.2e} "
                f"dH={res['traj_dH']:.1e} dL={res['traj_dL']:.1e}"
            )
    with open("xcheck8d_results.json", "w") as f:
        json.dump(out, f, indent=1)
    worst = max(max(r["rhs_rel"], r["rhs_abs"], r["traj_dr"], r["traj_dv"]) for r in out)
    print("WORST", worst)
