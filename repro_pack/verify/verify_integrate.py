#!/usr/bin/env python3
"""Layer 3 — independent high-precision re-integration of the v1.6.0 orbits.

This module contains a small, self-contained Taylor-series ODE integrator written from
scratch (arbitrary precision through ``python-flint`` / FLINT ``arb``), and uses it to
re-check the published spatial three-body periodic orbits directly from their refined
initial conditions (data/zenodo_v160/<tag>__refined.json):

  * period closure      || Phi_T(y0) - y0 ||_inf          (y0 in COM-free Jacobi coordinates)
  * T/2 reversor        Fix(S) residual at T/2, S = time reversal o R_z(pi) o (1<->2)
  * invariants          |H(T)-H(0)|, |L(T)-L(0)|, and H, |L| against the certified values
  * section crossings   number of crossings of the section  x . y = 0
  * Floquet spectrum    (optional, default: the representative orbit o6_m17)
                        12x12 monodromy by centred/forward finite differences, eigenvalues
                        with mpmath, compared with the certificate's s = 2 cos(2 pi alpha)

Nothing here imports any CosmoSpace engine code: the integrator, the Jacobi-coordinate
transformation and the Hamiltonian are re-derived in this file.

Exit code 0 iff every check passes.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq

TAGS = ["o6_m17", "o3_m13", "o2_m05"]


# ----------------------------------------------------------------------------- Taylor integrator
def _taylor_step(state, order, m3, prec):
    """Taylor coefficients (in t) of the 12D Jacobi state up to degree ``order``.

    State y = (x, y, xd, yd) in R^12,  x = r1-r2,  y = r3-(r1+r2)/2   (m1=m2=1, m3=m):
        x'' = -2 x/|x|^3 - m d13/|d13|^3 + m d23/|d23|^3,   d13 = x/2 - y, d23 = -x/2 - y
        y'' = (1 + m/2) (d13/|d13|^3 + d23/|d23|^3)
    Coefficients are generated order by order from the recurrences for |u|^2, sqrt, 1/s, s^-3.
    """
    ctx.prec = prec
    N = order
    S = [[arb(0)] * (N + 1) for _ in range(12)]
    for i in range(12):
        S[i][0] = state[i]
    sep = {}
    for nm in ("x", "d13", "d23"):
        sep[nm] = dict(u=[[arb(0)] * (N + 1) for _ in range(3)],
                       d=[arb(0)] * (N + 1), s=[arb(0)] * (N + 1),
                       q=[arb(0)] * (N + 1), p=[arb(0)] * (N + 1), w=[arb(0)] * (N + 1))
    half = arb(1) / 2
    for n in range(N):
        for nm in ("x", "d13", "d23"):
            u = sep[nm]["u"]
            for c in range(3):
                if nm == "x":
                    u[c][n] = S[c][n]
                elif nm == "d13":
                    u[c][n] = half * S[c][n] - S[3 + c][n]
                else:
                    u[c][n] = -half * S[c][n] - S[3 + c][n]
        for nm in ("x", "d13", "d23"):
            e = sep[nm]
            u = e["u"]
            if n == 0:
                dn = sum(u[c][0] * u[c][0] for c in range(3))
                e["d"][0] = dn
                e["s"][0] = dn.sqrt()
                e["q"][0] = 1 / e["s"][0]
                e["p"][0] = e["q"][0] * e["q"][0]
                e["w"][0] = e["p"][0] * e["q"][0]
            else:
                dn = sum(sum(u[c][k] * u[c][n - k] for k in range(n + 1)) for c in range(3))
                e["d"][n] = dn
                acc = arb(0)
                for k in range(1, n):
                    acc += e["s"][k] * e["s"][n - k]
                e["s"][n] = (dn - acc) / (2 * e["s"][0])
                acc = arb(0)
                for k in range(1, n + 1):
                    acc += e["s"][k] * e["q"][n - k]
                e["q"][n] = -acc / e["s"][0]
                acc = arb(0)
                for k in range(n + 1):
                    acc += e["q"][k] * e["q"][n - k]
                e["p"][n] = acc
                acc = arb(0)
                for k in range(n + 1):
                    acc += e["p"][k] * e["q"][n - k]
                e["w"][n] = acc
        X = sep["x"]
        A13 = sep["d13"]
        A23 = sep["d23"]
        ax = [arb(0)] * 3
        ay = [arb(0)] * 3
        for c in range(3):
            cwx = sum(X["w"][k] * X["u"][c][n - k] for k in range(n + 1))
            c13 = sum(A13["w"][k] * A13["u"][c][n - k] for k in range(n + 1))
            c23 = sum(A23["w"][k] * A23["u"][c][n - k] for k in range(n + 1))
            ax[c] = -2 * cwx - m3 * c13 + m3 * c23
            ay[c] = (1 + m3 / 2) * (c13 + c23)
        for c in range(3):
            S[c][n + 1] = S[6 + c][n] / (n + 1)
            S[3 + c][n + 1] = S[9 + c][n] / (n + 1)
            S[6 + c][n + 1] = ax[c] / (n + 1)
            S[9 + c][n + 1] = ay[c] / (n + 1)
    return S


def integrate(y0, t_end, m3, order=36, prec=256, tol_exp=-30, max_steps=200000):
    """Adaptive Taylor integration from t=0 to t_end.  Returns (y(t_end), n_steps, trace).

    Step size: h = min_k (tol / |c_k|)^(1/k) over the top coefficients of the series.
    Each step is evaluated by Horner's rule and re-centred (midpoint arithmetic).
    """
    ctx.prec = prec
    tol = arb(10) ** tol_exp
    t = arb(0)
    y = list(y0)
    steps = 0
    trace = []   # list of (t_float, y_float[12]) at step ends (for section crossing count)
    while t < t_end:
        S = _taylor_step(y, order, m3, prec)
        h = arb(1)
        for k in range(order - 3, order + 1):
            ck = max(abs(S[i][k]).abs_upper() for i in range(12))
            if ck > 0:
                hh = (tol / ck) ** (arb(1) / k)
                if hh < h:
                    h = hh
        rem = t_end - t
        if h > rem:
            h = rem
        yn = []
        for i in range(12):
            acc = S[i][order]
            for k in range(order - 1, -1, -1):
                acc = acc * h + S[i][k]
            yn.append(acc.mid())
        y = yn
        t = t + h
        steps += 1
        trace.append((float(t), [float(v) for v in y]))
        if steps > max_steps:
            raise RuntimeError("step limit exceeded")
    return y, steps, trace


# ----------------------------------------------------------------------------- physics helpers
def jacobi_to_rv(y, m3):
    """COM-free positions/velocities of the three bodies (m1=m2=1, m3=m)."""
    x, yy, xd, yd = y[0:3], y[3:6], y[6:9], y[9:12]
    M = 2 + m3
    c = m3 / M
    c3 = 2 / M
    r1 = [x[i] / 2 - c * yy[i] for i in range(3)]
    r2 = [-x[i] / 2 - c * yy[i] for i in range(3)]
    r3 = [c3 * yy[i] for i in range(3)]
    v1 = [xd[i] / 2 - c * yd[i] for i in range(3)]
    v2 = [-xd[i] / 2 - c * yd[i] for i in range(3)]
    v3 = [c3 * yd[i] for i in range(3)]
    return (r1, r2, r3), (v1, v2, v3)


def _n2(a):
    return sum(c * c for c in a)


def _dist(a, b):
    s = sum((a[i] - b[i]) * (a[i] - b[i]) for i in range(3))
    return s.sqrt()


def hamiltonian(y, m3):
    r, v = jacobi_to_rv(y, m3)
    kin = (_n2(v[0]) + _n2(v[1]) + m3 * _n2(v[2])) / 2
    pot = (1 / _dist(r[0], r[1]) + m3 / _dist(r[0], r[2]) + m3 / _dist(r[1], r[2]))
    return kin - pot


def angmom(y, m3):
    r, v = jacobi_to_rv(y, m3)

    def cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    l1, l2, l3 = cross(r[0], v[0]), cross(r[1], v[1]), cross(r[2], v[2])
    return [l1[i] + l2[i] + m3 * l3[i] for i in range(3)]


def initial_state(z0, vx, vy, vz, m3):
    """Li & Liao family: r1=(-1,0,0), r2=(1,0,0), r3=(0,0,z0);
    v1=(vx,vy,vz), v2=(vx,vy,-vz), v3=(-2vx/m3,-2vy/m3,0)."""
    k = 1 + 2 / m3
    return [arb(-2), arb(0), arb(0), arb(0), arb(0), z0,
            arb(0), arb(0), 2 * vz, -k * vx, -k * vy, arb(0)]


def reversor_residual(yh, m3):
    """Fix(S) residual at T/2 for S = time reversal o R_z(pi) o (1<->2):
       r1 - Rz r2 = 0,  v1 + Rz v2 = 0,  r3x = r3y = v3z = 0     (Rz(a) = (-a0,-a1,a2))."""
    r, v = jacobi_to_rv(yh, m3)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    res = ([r[0][i] - Rz(r[1])[i] for i in range(3)]
           + [v[0][i] + Rz(v[1])[i] for i in range(3)]
           + [r[2][0], r[2][1], v[2][2]])
    return max(abs(c).abs_upper() for c in res)


def count_section_crossings(trace):
    """Interior sign changes of the section function  b = x . y  along the sampled orbit.

    The final sample (t = T) is excluded: it is the closing point b = 0, which the
    certificate counts separately (crossings = interior_crossings + 1).
    """
    def b_of(y):
        return sum(y[i] * y[3 + i] for i in range(3))

    pts = trace[:-1] if len(trace) > 2 else trace
    prev = b_of(pts[0][1])
    n = 0
    for _, yf in pts[1:]:
        cur = b_of(yf)
        if prev != 0 and cur != 0 and (prev < 0) != (cur < 0):
            n += 1
        prev = cur
    return n


# ----------------------------------------------------------------------------- spectrum
def floquet_spectrum(y0, T, m3, order, prec, tol_exp, delta="1e-14"):
    """12x12 monodromy by forward differences in the 12 Jacobi variables and its eigenvalues."""
    import mpmath as mp

    ctx.prec = prec
    yT0, st, _ = integrate(y0, T, m3, order=order, prec=prec, tol_exp=tol_exp)
    d = arb(delta)
    n = 12
    M = [[0.0] * n for _ in range(n)]
    for j in range(n):
        yp = list(y0)
        yp[j] = yp[j] + d
        fp, _, _ = integrate(yp, T, m3, order=order, prec=prec, tol_exp=tol_exp)
        for i in range(n):
            M[i][j] = float((fp[i] - yT0[i]) / d)
    mp.mp.dps = 40
    ev = mp.eig(mp.matrix(M), left=False, right=False)
    return M, [(complex(e.real, e.imag)) for e in ev], st


# ----------------------------------------------------------------------------- per-orbit run
def run_orbit(tag, data: Path, order, prec, tol_exp, do_spectrum, delta):
    items = []

    def chk(name, ok, detail=None):
        items.append({"name": name, "ok": bool(ok), "detail": detail})

    cert = json.loads((data / f"{tag}__cert_{tag}.json").read_text())
    frame = json.loads((data / f"{tag}__frame.json").read_text())
    refined = json.loads((data / f"{tag}__refined.json").read_text())
    r = refined["refined"]
    ctx.prec = 400
    z0, vx, vy, vz, T = (arb(r[k]) for k in ("z0", "vx", "vy", "vz", "T"))
    m3 = arb(refined["masses"][2])
    ctx.prec = prec

    y0 = initial_state(z0, vx, vy, vz, m3)
    t0 = time.time()
    yh, st_h, _ = integrate(y0, T / 2, m3, order=order, prec=prec, tol_exp=tol_exp)
    yT, st_T, trace = integrate(y0, T, m3, order=order, prec=prec, tol_exp=tol_exp)
    t_int = time.time() - t0

    period_res = max(abs(yT[i] - y0[i]).abs_upper() for i in range(12))
    sym_res = reversor_residual(yh, m3)
    H0, HT, Hh = hamiltonian(y0, m3), hamiltonian(yT, m3), hamiltonian(yh, m3)
    dH = max(abs(H0 - HT).abs_upper(), abs(H0 - Hh).abs_upper())
    L0, LT = angmom(y0, m3), angmom(yT, m3)
    dL = max(abs(L0[i] - LT[i]).abs_upper() for i in range(3))
    absL = sum(c * c for c in L0).sqrt()

    thr = 1e-25
    chk("period_closure_residual_lt_1e-25", float(period_res) < thr,
        {"residual": float(period_res), "steps": st_T, "T": float(T)})
    chk("half_period_reversor_symmetry_residual_lt_1e-25", float(sym_res) < thr,
        {"residual": float(sym_res), "half_steps": st_h})
    chk("energy_and_angular_momentum_conservation_lt_1e-25",
        float(dH) < thr and float(dL) < thr, {"dH": float(dH), "dL": float(dL)})

    s1 = cert["stages"]["1_existence"]
    en_lo, en_hi = (fmpq(s1["energy"][0]), fmpq(s1["energy"][1]))
    ctx.prec = prec
    in_en = bool(arb(en_lo) < H0 < arb(en_hi))
    chk("H_inside_certified_energy_interval", in_en,
        {"H": float(H0.mid()), "interval_width": float(en_hi - en_lo)})

    mu = arb(frame["mu"])
    dmu = float((absL - mu).abs_upper())
    chk("absL_equals_certified_angular_momentum_mu", dmu < 1e-45,
        {"absL": float(absL.mid()), "diff": dmu})

    ncross = count_section_crossings(trace)
    cert_cross = int(cert["stages"]["1_existence"].get("interior_crossings", cert["cost"]["crossings"] - 1))
    chk("section_interior_crossings_count_equals_certificate", ncross == cert_cross,
        {"sampled_interior_crossings": ncross, "certificate_interior_crossings": cert_cross})

    summary = {
        "tag": tag, "orbit": cert["orbit"]["name"], "m3": float(m3), "T": float(T),
        "period_residual": float(period_res), "symmetry_residual": float(sym_res),
        "dH": float(dH), "dL": float(dL), "H": float(H0.mid()), "absL": float(absL.mid()),
        "steps_half": st_h, "steps_full": st_T, "seconds_integration": round(t_int, 1),
        "crossings_sampled": ncross,
    }

    if do_spectrum:
        ts = time.time()
        M, ev, _ = floquet_spectrum(y0, T, m3, order, prec, tol_exp, delta=delta)
        spec_s = time.time() - ts
        # elliptic pairs: complex eigenvalues with |Im| > 1e-4 (the trivial multipliers sit at 1)
        pairs = sorted([e for e in ev if abs(e.imag) > 1e-4 and e.imag > 0],
                       key=lambda z: -abs(z))
        alphas = sorted([abs(math.atan2(e.imag, e.real)) / (2 * math.pi) for e in pairs],
                        reverse=True)
        cert_alpha = sorted([float(a) for a in cert["stages"]["2_linear_stability"]["alpha"]],
                            reverse=True)
        cert_s = sorted([float((Fraction(str(p[0])) + Fraction(str(p[1]))) / 2)
                         for p in cert["stages"]["2_linear_stability"]["s"]], reverse=True)
        s_ours = sorted([2 * e.real for e in pairs], reverse=True)
        d_alpha = max(abs(a - b) for a, b in zip(alphas, cert_alpha)) if len(alphas) == 3 else None
        d_s = max(abs(a - b) for a, b in zip(s_ours, cert_s)) if len(s_ours) == 3 else None
        mod = max(abs(abs(e) - 1) for e in pairs) if pairs else None
        n_triv = sum(1 for e in ev if abs(e - 1) < 1e-3)

        chk("three_elliptic_pairs_found", len(pairs) == 3 and n_triv == 6,
            {"n_pairs": len(pairs), "n_trivial_near_1": n_triv,
             "max_abs_multiplier_minus_1": mod})
        chk("floquet_angle_alpha_matches_certificate_lt_1e-6",
            d_alpha is not None and d_alpha < 1e-6,
            {"alpha_recomputed": alphas, "alpha_certificate": cert_alpha, "max_diff": d_alpha})
        chk("floquet_s_eq_2Re_lambda_matches_certificate_lt_1e-6",
            d_s is not None and d_s < 1e-6,
            {"s_recomputed": s_ours, "s_certificate": cert_s, "max_diff": d_s})
        # non-resonance gap recomputed from the independently obtained angles
        if len(alphas) == 3:
            gap = min(abs(k1 * alphas[0] + k2 * alphas[1] + k3 * alphas[2]
                          - round(k1 * alphas[0] + k2 * alphas[1] + k3 * alphas[2]))
                      for k1 in range(-4, 5) for k2 in range(-4, 5) for k3 in range(-4, 5)
                      if (k1, k2, k3) != (0, 0, 0)
                      and abs(k1) + abs(k2) + abs(k3) <= 4)
        else:
            gap = None
        cgap = float(cert["stages"]["3_nonresonance"]["min_angle_gap_float"])
        chk("nonresonance_gap_from_floquet_matches_certificate_lt_1e-6",
            gap is not None and abs(gap - cgap) < 1e-6,
            {"gap_recomputed": gap, "gap_certificate": cgap})
        summary["spectrum"] = {
            "alpha_recomputed": alphas, "alpha_certificate": cert_alpha,
            "s_recomputed": s_ours, "s_certificate": cert_s,
            "max_abs_multiplier_minus_1": mod, "n_trivial_near_1": n_triv,
            "nonresonance_gap_recomputed": gap, "seconds": round(spec_s, 1),
            "eigenvalues": [f"{e.real:+.10e}{e.imag:+.10e}j" for e in ev],
        }
        summary["seconds_spectrum"] = round(spec_s, 1)

    npass = sum(1 for x in items if x["ok"])
    return {"tag": tag, "checks": len(items), "passed": npass, "failed": len(items) - npass,
            "status": "PASS" if npass == len(items) else "FAIL",
            "summary": summary, "items": items}


def main():
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-dir", default=str(here / "data" / "zenodo_v160"))
    ap.add_argument("--out", default=str(here / "results" / "layer3.json"))
    ap.add_argument("--orbits", nargs="+", default=TAGS)
    ap.add_argument("--spectra", default="o6_m17",
                    help="'none', 'all', or a comma list of tags (default: the representative o6_m17)")
    ap.add_argument("--order", type=int, default=36)
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--tol-exp", type=int, default=-30)
    ap.add_argument("--delta", default="1e-14")
    args = ap.parse_args()

    if args.spectra == "none":
        spec_tags = []
    elif args.spectra == "all":
        spec_tags = list(args.orbits)
    else:
        spec_tags = [t.strip() for t in args.spectra.split(",") if t.strip()]

    data = Path(args.data_dir)
    t0 = time.time()
    print("=" * 78)
    print(f" Layer 3 — independent {args.prec}-bit Taylor re-integration (new code, no project engine)")
    print("=" * 78)
    report = {"layer": "3_independent_integration", "orbits": []}
    for tag in args.orbits:
        try:
            res = run_orbit(tag, data, args.order, args.prec, args.tol_exp,
                            tag in spec_tags, args.delta)
        except Exception as exc:          # corrupted / tampered file -> graceful FAIL, not a crash
            res = {"tag": tag, "checks": 1, "passed": 0, "failed": 1, "status": "FAIL",
                   "summary": {"tag": tag, "orbit": "?", "m3": float("nan"), "T": float("nan"),
                               "period_residual": float("nan"), "symmetry_residual": float("nan"),
                               "dH": float("nan"), "dL": float("nan"), "crossings_sampled": -1,
                               "seconds_integration": 0},
                   "items": [{"name": "integration_exception", "ok": False, "detail": repr(exc)}]}
        report["orbits"].append(res)
        s = res["summary"]
        print(f"[{res['status']}] {tag}  {s['orbit']}  m3={s['m3']}  T={s['T']:.10f}  "
              f"{res['passed']}/{res['checks']} checks  ({s['seconds_integration']} s"
              + (f" + spectrum {s.get('seconds_spectrum', 0)} s" if tag in spec_tags else "") + ")")
        for it in res["items"]:
            flag = "PASS" if it["ok"] else "FAIL"
            print(f"    {flag}  {it['name']}   {json.dumps(it['detail'])[:160]}")
    total = sum(o["checks"] for o in report["orbits"])
    passed = sum(o["passed"] for o in report["orbits"])
    report["checks"], report["passed"] = total, passed
    report["failed"] = total - passed
    report["status"] = "PASS" if passed == total else "FAIL"
    report["seconds"] = round(time.time() - t0, 1)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print("-" * 78)
    print(f" Layer 3: {report['status']}  ({passed}/{total} checks, {report['seconds']} s) -> {out}")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
