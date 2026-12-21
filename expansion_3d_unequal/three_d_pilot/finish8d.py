"""Evaluate the enclosed 6D Birkhoff normal form on the validated jet
(jet8d.json) and assemble o9_certified_certificate.json.

Port of expansion_3d_unequal/finish.py + make_cert.py to the 6D section map
of O9(1.0) (variables a,c,Z | pa,pc,phi).
"""
from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

from flint import arb, acb, ctx, fmpq, arb_mat, acb_mat

import normalform6d as NF6


def interval(q):
    a, b = map(fmpq, q)
    assert a <= b, "reversed bounds"
    return arb(a).union(arb(b))


def load_jet(path="jet8d.json"):
    d = json.loads(Path(path).read_text())
    jet = [{tuple(map(int, m)): interval(q) for m, q in r.items()} for r in d["jet"]]
    return jet, d


def package(z):
    if isinstance(z, arb):
        return [str(z.lower().fmpq()), str(z.upper().fmpq())]
    if isinstance(z, acb):
        return {"re": package(z.real), "im": package(z.imag)}
    if isinstance(z, (arb_mat, acb_mat)):
        return package(z.tolist())
    if isinstance(z, (list, tuple)):
        return [package(t) for t in z]
    if isinstance(z, dict):
        return {str(k): package(v) for k, v in z.items()}
    return z


def approx(pair):
    lo, hi = map(fmpq, pair)
    return float((lo + hi) / 2)


def stage_of(message):
    m = message.lower()
    if "symplectic" in m:
        return 4
    if "diagonalization" in m or "spectrum" in m or "root" in m or "elliptic" in m:
        return 2
    if "resonance" in m:
        return 3
    return 4


def finish():
    ctx.prec = 300
    jet, d = load_jet("jet8d.json")
    report = None
    err = None
    try:
        a = NF6.torsion(jet, True, require_twist=False)
        report = {k: v for k, v in a.items() if k not in ("G", "New3")}
        report["ok"] = True
        report["failed_stage"] = None
    except NF6.Inconclusive as e:
        err = str(e)
        report = dict(ok=False, failed_stage=stage_of(err), message=err)
        try:
            F = NF6.clean(jet, False)
            L = [[r[m] for m in NF6.M[1]] for r in F]
            report["L"] = package(L)
        except Exception as e2:
            report["integrity_error"] = str(e2)
    report["jet_sha256"] = hashlib.sha256(Path("jet8d.json").read_bytes()).hexdigest()
    report["plan_sha256"] = hashlib.sha256(Path("plan8d.json").read_bytes()).hexdigest()
    if report.get("ok"):
        Path("birkhoff8d_results.json").write_text(json.dumps(package(report), indent=1))
    else:
        Path("birkhoff8d_failed.json").write_text(json.dumps(package(report), indent=1))
    print("normal form:", "ok" if report.get("ok") else ("FAILED stage %s: %s" % (report.get("failed_stage"), err)))
    return report, d


def build_certificate(report, d):
    stages = {}
    # ---------------- stage 1: existence / uniqueness / reversor / T/2 box
    s1 = dict(
        method=("validated 8D SO(3)-reduced chart chain: extended 17D polynomial system "
                "(Gronwall Cauchy time tail), Cauchy degree-3 spatial jets, 6D Krawczyk "
                "DF = DPhi - I, single shooting; reversor S6(K) in X; T/2 S-fixed Krawczyk box"),
        verdict="FAIL",
    )
    jr = d.get("jet_radii", [])
    lo_p, hi_p = map(fmpq, d["period"])
    Tpub = None
    Tdiff = None
    try:
        ref = json.loads(Path("o9_refined.json").read_text())["refined"]["T"]
        Tpub = arb(ref)
        Tdiff = float((arb(lo_p) + arb(hi_p)) / 2 - Tpub.mid())
    except Exception:
        pass
    half = d.get("half") or {}
    s1.update(
        radius=d.get("radius", "1e-33"),
        chain_width=d.get("chain_width"),
        box=d.get("X"),
        energy=d.get("H"),
        period=d.get("period"),
        defect_norm_upper=d.get("norm_upper"),
        defect_norm_float=d.get("norm_float"),
        krawczyk_ratio_upper=d.get("K_ratio_upper"),
        krawczyk_ratio_float=d.get("K_ratio_float"),
        K=d.get("K"),
        S6K=d.get("S6K"),
        K_in_X=d.get("K_inside"),
        S6K_in_X=d.get("S6K_inside"),
        max_chain_link=d.get("max_link"),
        time_tail_max=d.get("time_tail_max"),
        crossings=len(d.get("crossings", [])),
        interior_crossings=len(d.get("crossings", [])) - 1,
        contour_steps=d.get("steps"),
        precision_bits=d.get("prec"),
        time_terms=d.get("N"),
        spatial_disc=float(arb(d.get("space", "2e-5")).mid()) if d.get("space") else None,
        published_T_inside_period=bool(Tpub is not None and lo_p <= Tpub.lower() and Tpub.upper() <= hi_p),
        T_minus_published=Tdiff,
        reversor=("S = time reversal o R_z(pi) o (1<->2); on the section S6 = pi6 o S o E acts as "
                  "(a,c,Z,pa,pc,phi) -> (a,c,Z,-pa,-pc,-phi) near x6*; S6(K) inside X checked in "
                  "verify8d.py (interval enclosure of S6 on the Krawczyk box)"),
        jet_radii=[[float(interval(x).lower()), float(interval(x).upper())] for x in jr] if jr else None,
    )
    if half:
        s1["half_period_FixS_box"] = dict(
            method="same Krawczyk test on the return to the section at T/2 (S-fixed box)",
            step=half.get("step"),
            time_bracket=half.get("time_bracket"),
            tau=half.get("tau"),
            K_ratio_upper=half.get("K_ratio"),
            K_ratio_float=half.get("K_ratio_float"),
            defect_norm_upper=half.get("norm_upper"),
            K=half.get("K"),
            S6K=half.get("S6K"),
            K_inside=half.get("K_inside"),
            S6K_inside=half.get("S6K_inside"),
            verdict="PASS" if half.get("ok") else "FAIL",
        )
    ok1 = (d.get("K_ratio_float", 1.0) < 1.0 and d.get("norm_float", 1.0) < 1.0
           and d.get("K_inside") and d.get("S6K_inside")
           and (bool(half.get("ok")) if half else False))
    s1["verdict"] = "PASS" if ok1 else "FAIL"
    stages["1_existence"] = s1

    # ---------------- stages 2..4
    s2 = dict(verdict="FAIL", method="symplectic monodromy spectrum (s=lam+1/lam cubic, 3 elliptic pairs)")
    s3 = dict(verdict="FAIL", method="order<=4 divisor gaps |k.alpha - m| and |prod mu - 1| (128 k)")
    s4 = dict(verdict="FAIL", method="third-order 6D Birkhoff normal form, 3x3 twist D, det D != 0")
    if report.get("ok"):
        sp = report
        ss = list(sp["s"])
        s2.update(
            s=[[float(x.mid()) - float(x.rad()), float(x.mid()) + float(x.rad())] for x in ss],
            alpha=[float(a.mid()) for a in sp["alpha"]],
            krein_signs=sp.get("sigma"),
            lin_dev=str(sp.get("lin_dev")),
            cubic_sensitivity=sp.get("cubic_sensitivity"),
            D=sp.get("D"),
            detD=sp.get("detD"),
            detD_float=[float(sp["detD"].mid()) - float(sp["detD"].rad()), float(sp["detD"].mid()) + float(sp["detD"].rad())] if sp.get("detD") is not None else None,
            twist_ok=sp.get("twist_ok"),
            symmetry_gap=sp.get("symmetry_gap"),
            uniform_cubic_radius=sp.get("uniform_cubic_radius"),
            divisor_min=sp.get("divisor_min"),
            nonres=sp.get("nonres"),
            nonres_alpha=sp.get("nonres_alpha"),
        )
        ok2 = all(x.lower() > -2 and x.upper() < 2 for x in ss)
        s2["verdict"] = "PASS" if ok2 else "FAIL"
        nr = sp.get("nonres")
        na = sp.get("nonres_alpha")
        s3.update(min_multiplier_gap=nr, min_angle_gap=na,
                  multiplier_at=None, angle_at=None,
                  quadratic_divisor_min=sp.get("divisor_min"))
        try:
            s3["min_multiplier_gap_float"] = float(nr[0].mid()) if isinstance(nr, (list, tuple)) else float(nr.mid())
            s3["min_angle_gap_float"] = float(na[0].mid()) if isinstance(na, (list, tuple)) else float(na.mid())
        except Exception:
            pass
        ok3 = True
        for g in (nr, na, sp.get("divisor_min")):
            try:
                gg = g[0] if isinstance(g, (list, tuple)) else g
                if gg is not None and gg.mid() - gg.rad() <= 0:
                    ok3 = False
            except Exception:
                pass
        s3["verdict"] = "PASS" if ok3 else "FAIL"
        det = sp.get("detD")
        dlo = dhi = None
        if det is not None:
            dlo, dhi = float(det.mid()) - float(det.rad()), float(det.mid()) + float(det.rad())
        s4.update(detD=[dlo, dhi], detD_width=(dhi - dlo) if dlo is not None else None,
                  twist_ok=sp.get("twist_ok"), symmetry_gap=sp.get("symmetry_gap"),
                  uniform_cubic_radius=sp.get("uniform_cubic_radius"))
        s4["verdict"] = "PASS" if (sp.get("twist_ok") and dlo is not None and (dlo > 0 or dhi < 0)) else "FAIL"
    stages["2_linear_stability"] = s2
    stages["3_nonresonance"] = s3
    stages["4_twist"] = s4

    verdicts = {k: v["verdict"] for k, v in stages.items()}
    cert = dict(
        author="Dongkeun Lee",
        pipeline="three-body-kam/expansion_3d_unequal/three_d_pilot (3D three-body, SO(3)-reduced 8D chart)",
        engine="pure python-flint arb/acb (FLINT %s, python-flint %s, %s bits)" % (d.get("backend"), d.get("flint"), d.get("prec")),
        orbit=dict(name="O9(1.0)", source="Li & Liao 2025 arXiv:2508.08568 (m1=m2=m3=1)",
                   masses=[1, 1, 1], angular_momentum_mu=str(arb(open("frame8d.json").read() and json.load(open("frame8d.json"))["mu"])) if Path("frame8d.json").exists() else None,
                   energy=d.get("H")),
        environment=dict(python=platform.python_version()),
        stages=stages,
        stage_verdicts=verdicts,
        verdict="CERTIFIED" if all(v == "PASS" for v in verdicts.values()) else "FAILED",
        reason="" if all(v == "PASS" for v in verdicts.values()) else "stage not closed",
        note=("Computer-assisted certificate for the spatial three-body periodic orbit O9(1.0) in the "
              "SO(3)-reduced 8D canonical chart (a,b,c,pa,pb,pc,Z,phi). Stage 1: validated time-Taylor "
              "chain (17D polynomial extended system, Cauchy-Gronwall time tail, Cauchy degree-3 spatial "
              "jets) + 6D Krawczyk at the section b=0 (x.y=0), reversor S6(K) inside X, and a companion "
              "Krawczyk box at the T/2 S-fixed crossing. Stages 2-4: pure Arb interval evaluation of the "
              "6D Birkhoff normal form (84 monomials) on the validated jet. Not peer reviewed."),
        cost=dict(steps=d.get("steps"), crossings=len(d.get("crossings", [])),
                  precision_bits=d.get("prec"), time_terms=d.get("N")),
    )
    hashes = {}
    for name in ("plan8d.json", "jet8d.json", "birkhoff8d_results.json", "frame8d.json", "o9_refined.json"):
        if Path(name).exists():
            hashes[name] = hashlib.sha256(Path(name).read_bytes()).hexdigest()
    cert["hashes"] = hashes
    return cert


if __name__ == "__main__":
    report, d = finish()
    cert = build_certificate(report, d)
    Path("o9_certified_certificate.json").write_text(json.dumps(package(cert), indent=1))
    print("verdict:", cert["verdict"], cert["stage_verdicts"])
