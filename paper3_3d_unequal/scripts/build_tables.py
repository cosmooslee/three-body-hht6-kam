#!/usr/bin/env python3
"""
build_tables.py -- parse the archived (read-only) 3D three-body certificate /
independent-verification JSON of

    three-body-kam/expansion_3d_unequal/three_d_pilot/     (O9(1.0) pilot: certificate,
                                                            independent 235-bit verifier)
    three-body-kam/expansion_3d_unequal/three_d_c_engine/orbits/<tag>/
                                                            (cert_<tag>.json, independent1.json,
                                                             refined.json, frame.json, plan8d.json,
                                                             birkhoff8d_results.json)
    three-body-kam/expansion_3d_unequal/three_d_c_engine/   (registry.json, candidates.json,
                                                             half_hits.json, screen15.json,
                                                             bench_*.json, _fast8d.c)
    three-body-kam/expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt

and generate the LaTeX table fragments, the machine-readable summaries and
the numeric macros used by main.tex.

The discovery of certified orbits is data-driven: every tag in
orbits/registry.json for which a certificate exists is included automatically
(with the pilot O9(1.0) certificate for tag o9), and every registry tag without
a certificate is reported as a pending candidate.  Re-running the script after
O2(0.4) (tag o2_m04) obtains its certificate adds the sixth orbit to every
table and macro without editing main.tex.

Outputs (all inside three-body-kam/paper3_3d_unequal/):
    data/summary_orbits.json        one record per certified orbit
    data/summary_candidates.json    the 15 screened candidates + status
    data/summary_catalog.json       catalogue and screening counts
    data/summary_bench.json         engine benchmark / regression snapshot
    data/summary_tol.json           O4(2.0) tol=1e-30 -> 1e-34 escalation
    tables/tab_orbits.tex
    tables/tab_stage1.tex
    tables/tab_stage23.tex
    tables/tab_stage4.tex
    tables/tab_independent.tex
    tables/tab_params.tex
    tables/tab_candidates.tex
    tables/tab_excl.tex
    tables/tab_bench_ops.tex
    tables/tab_bench_step.tex
    tables/tab_regression.tex
    tables/tab_tol.tex
    tables/macros.tex

No input file is modified.  Everything is deterministic: re-running reproduces
the same bytes (no timestamp is written).
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent                       # three-body-kam/paper3_3d_unequal/
ROOT = PKG.parent                       # three-body-kam/
EXP = ROOT / "expansion_3d_unequal"
ENG = EXP / "three_d_c_engine"
PILOT = EXP / "three_d_pilot"
ORBITS = ENG / "orbits"
CATALOG = EXP / "data" / "initial-condition-of-3D-periodic-orbits.txt"

TABLES = PKG / "tables"
DATA = PKG / "data"

# ----------------------------------------------------------------------------
# formatting helpers
# ----------------------------------------------------------------------------

def fnum(s):
    """float from a source string that may be an exact rational 'a/b'."""
    if isinstance(s, (int, float)):
        return float(s)
    s = str(s).strip()
    if "/" in s and " " not in s:
        return float(Fraction(s))
    return float(s)


def sci(x, digits=3, direction=0, mathmode=True):
    """x -> LaTeX scientific notation with `digits` decimals of the mantissa.

    direction=+1 rounds the printed number up (for certified upper bounds),
    direction=-1 rounds it down (for certified lower bounds), 0 rounds to nearest.
    """
    if x == 0:
        return "$0$" if mathmode else "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / (10.0 ** e)
    scale = 10 ** digits
    if direction > 0:
        mv = math.ceil(m * scale - 1e-9) / scale
    elif direction < 0:
        mv = math.floor(m * scale + 1e-9) / scale
    else:
        mv = round(m * scale) / scale
    if abs(mv) >= 10.0:
        e += 1
        m = x / (10.0 ** e)
        if direction > 0:
            mv = math.ceil(m * scale - 1e-9) / scale
        elif direction < 0:
            mv = math.floor(m * scale + 1e-9) / scale
        else:
            mv = round(m * scale) / scale
    ms = f"{mv:.{digits}f}"
    if not mathmode:
        return f"{ms}e{e}"
    return f"${ms}\\times10^{{{e}}}$"


def sig(x, n=4, direction=0, mathmode=True):
    return sci(x, digits=n - 1, direction=direction, mathmode=mathmode)


def interval_sci(lo, hi, mathmode=True):
    """An interval [lo, hi] rounded outward with enough digits to show both ends."""
    mag = max(abs(lo), abs(hi))
    w = abs(hi - lo)
    if w == 0:
        n = 8
    else:
        need = int(math.ceil(math.log10(mag / w))) + 2 if mag > 0 else 6
        n = max(4, min(need, 14))
    if not mathmode:
        return f"[{sig(lo, n, -1, False)}, {sig(hi, n, +1, False)}]"
    return f"$[{sig(lo, n, -1, True)[1:-1]},\\ {sig(hi, n, +1, True)[1:-1]}]$"


def fixed(x, d):
    return f"{x:.{d}f}"


def fixed_down(x, d):
    """Round toward zero at d decimals (for certified lower bounds)."""
    q = 10 ** d
    return f"{math.floor(x * q) / q:.{d}f}"


def em(s):
    """turn a $...$ string into \\ensuremath{...} so it works in text and math."""
    if isinstance(s, str) and s.startswith("$") and s.endswith("$"):
        return "\\ensuremath{" + s[1:-1] + "}"
    return s


def p10_from_str(s):
    """'1e-29' -> '$10^{-29}$'."""
    v = float(s)
    e = round(math.log10(v))
    if abs(v - 10.0 ** e) > 1e-9 * abs(v):
        return sci(v, 3)
    return f"$10^{{{e}}}$"


def num_mid(v):
    """Midpoint float of an archived scalar or interval.

    Accepted forms:
      float / int
      'a/b' (exact rational)
      '[x +/- r]' (Arb string)
      [lo, hi] with rational or decimal strings
    """
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return 0.5 * (num_mid(v[0]) + num_mid(v[1]))
    s = str(v).strip()
    if s.startswith("["):
        inner = s[1:-1].strip()
        if "+/-" in inner:
            inner = inner.split("+/-")[0].strip()
        if "±" in inner:
            inner = inner.split("±")[0].strip()
        if "," in inner and "/" in inner:
            parts = [p.strip() for p in inner.split(",")]
            return 0.5 * (num_mid(parts[0]) + num_mid(parts[1]))
        # single Arb value "[1.23 +/- 4e-60]"
        s = inner
    if "/" in s:
        return float(Fraction(s))
    return float(s)


def num_hi(v):
    """Upper end of an archived interval [lo, hi]."""
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return num_hi(v[1])
    return num_mid(v)


def num_lo(v):
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return num_lo(v[0])
    return num_mid(v)


def arb_float(s):
    """Midpoint float of an Arb print string '[1.23 +/- 4e-60]' or a rational."""
    if isinstance(s, (int, float)):
        return float(s)
    t = str(s).strip()
    if t.startswith("["):
        t = t[1:-1]
        t = t.split("+/-")[0].split("±")[0].strip()
    return fnum(t)


# ----------------------------------------------------------------------------
# loaders
# ----------------------------------------------------------------------------

def _rel(p: Path) -> str:
    return str(p.relative_to(ROOT))


def load_independent(tag, cert_s1):
    """Independent stage-1 result for one orbit (multi verifier or pilot verifier)."""
    if tag == "o9":
        fp = PILOT / "indep_o9_results.json"
        ind = json.loads(fp.read_text())
        m = re.search(r"(\d+)-bit", ind["arithmetic"])
        o = re.search(r"ORDER=(\d+)", ind["arithmetic"])
        d = re.search(r"D=(\d+)", ind["arithmetic"])
        def _ok():
            return bool(ind["K_inside"] and ind["S6K_inside"]
                        and ind["half"].get("ok") and ind["period_inside_claim"]
                        and ind["K_ratio_float"] < 1.0
                        and ind["half"]["K_ratio_float"] < 1.0)
        return {
            "file": _rel(fp),
            "verdict": "PASS" if _ok() else "FAIL",
            "bits": int(m.group(1)),
            "order": int(o.group(1)),
            "tangent_degree": int(d.group(1)),
            "steps": ind["steps"],
            "crossings": ind["crossings"],
            "interior_crossings": ind.get("crossing_count_internal", ind["crossings"] - 1),
            "contraction": ind["defect_norm_float"],
            "peak_deviation": ind["peak_deviation_float"],
            "time_tail_max": ind["time_tail_max_float"],
            "defect_max": ind["defect_max_float"],
            "K_ratio": ind["K_ratio_float"],
            "half_K_ratio": ind["half"]["K_ratio_float"],
            "K_distance": ind["K_distance_float"],
            "K_inside": bool(ind["K_inside"]),
            "S6K_inside": bool(ind["S6K_inside"]),
            "DPhi_minus_I_norm": ind.get("DPhi_minus_I_norm_float"),
            "chain_tolerance": num_mid(ind["chain_tolerance"]),
            "chain_width_claim": num_mid(ind["chain_tolerance"]),
            "period_inside_claim": bool(ind["period_inside_claim"]),
            "shift_final_n": ind.get("shift_final_n", 0),
            "shift_half_n": ind.get("shift_half_n", 0),
            "seconds_prove": ind.get("seconds_prove"),
            "seconds_total": ind.get("seconds_total"),
            "driver": _rel(fp),
            "scope": ind.get("scope"),
            "selftest": ind.get("selftest"),
        }
    fp = ORBITS / tag / "independent1.json"
    ind = json.loads(fp.read_text())
    return {
        "file": _rel(fp),
        "verdict": ind["verdict"],
        "bits": ind["bits"],
        "order": ind["order"],
        "tangent_degree": ind["tangent_degree"],
        "steps": ind["steps"],
        "crossings": ind["crossings"],
        "interior_crossings": ind.get("crossing_count_internal", ind["crossings"] - 1),
        "contraction": ind["contraction"],
        "peak_deviation": ind["peak_deviation_float"],
        "time_tail_max": ind["time_tail_max_float"],
        "defect_max": ind["defect_max_float"],
        "K_ratio": ind["K_ratio_float"],
        "half_K_ratio": ind["half"]["K_ratio_float"],
        "K_distance": ind["K_distance_float"],
        "K_inside": bool(ind["K_inside"]),
        "S6K_inside": bool(ind["S6K_inside"]),
        "DPhi_minus_I_norm": ind.get("DPhi_minus_I_norm_float"),
        "chain_tolerance": ind.get("chain_tolerance_float", num_mid(ind.get("chain_tolerance"))),
        "chain_width_claim": ind.get("chain_width_claim_float", num_mid(ind.get("chain_width_claim"))),
        "period_inside_claim": bool(ind["period_inside_claim"]),
        "shift_final_n": ind.get("shift_final_n", 0),
        "shift_half_n": ind.get("shift_half_n", 0),
        "seconds_prove": ind.get("seconds_prove"),
        "seconds_total": ind.get("seconds_total_last_run", ind.get("seconds_total")),
        "driver": _rel(fp),
        "scope": ind.get("scope"),
        "selftest": ind.get("selftest"),
    }


def load_orbits():
    """All certified orbits plus registry entries that have no certificate yet."""
    reg = json.loads((ORBITS / "registry.json").read_text())
    certified, pending = [], []
    for tag, meta in reg.items():
        if tag == "o9":
            cert_fp = PILOT / "o9_certified_certificate.json"
            plan_fp = PILOT / "plan8d.json"
            ref_fp = PILOT / "o9_refined.json"
            frame_fp = PILOT / "frame8d.json"
            birk_fp = PILOT / "birkhoff8d_results.json"
        else:
            cert_fp = ORBITS / tag / f"cert_{tag}.json"
            plan_fp = ORBITS / tag / "plan8d.json"
            ref_fp = ORBITS / tag / "refined.json"
            frame_fp = ORBITS / tag / "frame.json"
            birk_fp = ORBITS / tag / "birkhoff8d_results.json"
        idx = int(meta["idx"])
        m3_str = str(meta["m3"])
        m3 = float(m3_str)
        m3_lit = (f"{m3:.1f}" if m3 == int(m3) else f"{m3:g}")
        name = f"O_{idx}({m3_lit})"
        if not cert_fp.exists():
            # Registry tags without a certificate are not certified orbits of
            # the paper and are not pending candidates of the 15-row
            # short-period screen (every candidate is resolved: 6 certified,
            # 9 excluded).  They are reported by main() and by load_extended().
            continue
        cert = json.loads(cert_fp.read_text())
        st = cert["stages"]
        s1, s2, s3, s4 = (st["1_existence"], st["2_linear_stability"],
                          st["3_nonresonance"], st["4_twist"])
        plan = json.loads(plan_fp.read_text())
        refined = json.loads(ref_fp.read_text())
        frame = json.loads(frame_fp.read_text())
        birk = json.loads(birk_fp.read_text())
        ind = load_independent(tag, s1)

        lo_f, hi_f = (Fraction(x) for x in s1["period"])
        T_mid = float((lo_f + hi_f) / 2)
        T_width = float(hi_f - lo_f)
        try:
            T_ref = float(refined["refined"]["T"])
            T_ref_f = Fraction(str(refined["refined"]["T"]))
        except Exception:
            T_ref = T_mid
            T_ref_f = none if False else (lo_f + hi_f) / 2
        try:
            E_ref = float(refined.get("E", "nan"))
        except Exception:
            E_ref = float("nan")

        s_stored = [num_mid(x) for x in s2["s"]]
        a_stored = [num_mid(x) for x in s2["alpha"]]
        # present in ascending-alpha order (alpha_1 < alpha_2 < alpha_3);
        # the certificate's Krein signs are stored in that order already.
        order = sorted(range(3), key=lambda i: a_stored[i])
        alpha = [a_stored[i] for i in order]
        s_ord = [s_stored[i] for i in order]
        krein = list(s2["krein_signs"])

        hp = s1.get("half_period_FixS_box", {})
        detD = [float(s4["detD"][0]), float(s4["detD"][1])]
        jr = [num_hi(x) for x in s1["jet_radii"]]
        sg_max = 0.0
        for g in s4.get("symmetry_gap") or []:
            sg_max = max(sg_max, abs(num_mid(g[0])), abs(num_mid(g[1])))

        rec = {
            "tag": tag,
            "idx": idx,
            "m3": m3,
            "m3_str": m3_str,
            "m3_lit": m3_lit,
            "name": name,
            "cert_file": _rel(cert_fp),
            "plan_file": _rel(plan_fp),
            "refined_file": _rel(ref_fp),
            "frame_file": _rel(frame_fp),
            "birkhoff_file": _rel(birk_fp),
            "masses": [1, 1, (int(m3) if m3 == int(m3) else m3)],
            "mass_triple_tex": f"$1,\\,1,\\,{m3_lit}$",
            "mu": arb_float(cert["orbit"]["angular_momentum_mu"]),
            "mu_str": str(cert["orbit"]["angular_momentum_mu"]),
            "T": T_mid,
            "T_width": T_width,
            "T_refined": T_ref,
            "T_minus_refined": s1.get("T_minus_published"),
            "refined_period_inside": bool(lo_f <= T_ref_f <= hi_f)
                                     and bool(s1.get("published_T_inside_period")),
            "period_lo": float(lo_f),
            "period_hi": float(hi_f),
            "energy": E_ref,
            "verdict": cert["verdict"],
            "stage_verdicts": cert["stage_verdicts"],
            "steps": s1["contour_steps"],
            "crossings": s1["crossings"],
            "interior_crossings": s1["interior_crossings"],
            "radius": str(s1["radius"]),
            "chain_width": str(s1["chain_width"]),
            "defect_norm": s1["defect_norm_float"],
            "krawczyk_ratio": s1["krawczyk_ratio_float"],
            "half_krawczyk_ratio": hp.get("K_ratio_float"),
            "half_step": hp.get("step"),
            "half_verdict": hp.get("verdict"),
            "K_in_X": bool(s1["K_in_X"]),
            "S6K_in_X": bool(s1["S6K_in_X"]),
            "max_chain_link": num_hi(s1["max_chain_link"]),
            "time_tail_max": num_hi(s1["time_tail_max"]),
            "jet_radii": jr,
            "precision_bits": s1["precision_bits"],
            "time_terms": s1["time_terms"],
            "spatial_disc": s1["spatial_disc"],
            "s": s_ord,
            "alpha": alpha,
            "krein": krein,
            "lin_dev": arb_float(s2.get("lin_dev")),
            "min_multiplier_gap": s3["min_multiplier_gap_float"],
            "min_angle_gap": s3["min_angle_gap_float"],
            "quadratic_divisor_min": num_mid(s3["quadratic_divisor_min"]),
            "detD": detD,
            "detD_width": s4["detD_width"],
            "twist_ok": bool(s4["twist_ok"]),
            "uniform_cubic_radius": num_mid(s4["uniform_cubic_radius"]),
            "symmetry_gap_max": sg_max,
            "plan": {
                "N": plan["N"], "M": plan["M"], "space": plan["space"],
                "width": plan["width"], "tol": plan["tol"], "Hmax": plan["Hmax"],
                "R_disc": plan.get("R_disc"), "steps": len(plan["steps"]),
                "bits": plan["bits"],
            },
            "refined": {
                "z0": refined["refined"]["z0"],
                "vx": refined["refined"]["vx"],
                "vy": refined["refined"]["vy"],
                "vz": refined["refined"]["vz"],
                "T": refined["refined"]["T"],
                "hist_last": (refined.get("hist") or [None])[-1],
                "closure_abs_upper": refined.get("closure_abs_upper"),
                "fixS_half_max": (max(abs(x) for x in refined["fixS_residual_half"])
                                  if refined.get("fixS_residual_half") else None),
                "bits": refined.get("bits"),
                "digits": refined.get("digits"),
            },
            "frame": {
                "x6star": [str(x) for x in frame.get("x6star", [])],
                "mu": frame.get("mu"),
                "E": frame.get("E"),
            },
            "ind": ind,
        }
        certified.append(rec)
    certified.sort(key=lambda r: (r["m3"], r["idx"]))
    pending.sort(key=lambda r: (r["m3"], r["idx"]))
    return certified, pending


def load_candidates(certified, pending):
    cand = json.loads((ENG / "candidates.json").read_text())
    cert_tags = {(r["idx"], round(r["m3"], 6)) for r in certified}
    pend_tags = {(r["idx"], round(r["m3"], 6)) for r in pending}
    out = []
    for c in cand:
        idx, m3 = int(c["idx"]), float(c["m3"])
        key = (idx, round(m3, 6))
        if key in cert_tags:
            status = "CERTIFIED"
        elif key in pend_tags:
            status = "pending"
        else:
            status = "out"
        m3_lit = f"{m3:.1f}" if m3 == int(m3) else f"{m3:g}"
        out.append({
            "idx": idx, "m3": m3, "m3_lit": m3_lit,
            "name": f"O_{idx}({m3_lit})",
            "T": float(c["T"]),
            "cmin": float(c["cmin"]),
            "gap": float(c["gap"]),
            "rmin": float(c["rmin"]),
            "bdot": float(c["bdot"]),
            "status": status,
        })
    out.sort(key=lambda r: (r["m3"], r["idx"]))
    return out


def load_catalog():
    rows = []
    for ln in CATALOG.read_text().splitlines():
        m = re.match(r"^O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])",
                     ln.strip())
        if m:
            rows.append(m.groups())
    n_all = len(rows)
    n_S = sum(1 for r in rows if r[7] == "S")
    short = [r for r in rows if r[7] == "S" and float(r[6]) < 15.0]
    half = json.loads((ENG / "half_hits.json").read_text())
    scr = json.loads((ENG / "screen15.json").read_text())
    return {
        "rows_total": n_all,
        "stable": n_S,
        "unstable": n_all - n_S,
        "stable_T_lt_15": len(short),
        "half_return_hits": len(half),
        "screen15_rows": len(scr),
        "m3_values": sorted({r[1] for r in rows}, key=float),
    }


def load_extended(certified):
    """Extended screening T in [15,40): probe rows -> half-period hits -> screen.

    Sources (read-only): screen_ext_probe_15_40.json (all linearly stable rows
    of the catalogue with 15 <= T < 40 and their half-period probe) and
    screen_ext_candidates.json (the half-period hits screened with the 12x12
    monodromy, non-resonance gap, r_min and momentum-sphere cap).  A row is a
    threshold-passing candidate iff it is elliptic, gap >= 0.004, r_min > 0.045
    and kappa < 1, the same thresholds as the short-period screen.
    """
    probe = json.loads((ENG / "screen_ext_probe_15_40.json").read_text())
    ext = json.loads((ENG / "screen_ext_candidates.json").read_text())
    cert_keys = {(int(r["idx"]), round(float(r["m3"]), 6)) for r in certified}
    rows = []
    for x in ext:
        idx, m3 = int(x["idx"]), float(x["m3"])
        gap = x.get("gap_angle")
        rmin = float(x["rmin"])
        cmin = float(x["cmin"])
        ell = bool(x.get("elliptic"))
        gapv = float(gap) if gap is not None else None
        key = (idx, round(m3, 6))
        passes = bool(ell and gapv is not None and gapv >= 0.004
                      and rmin > 0.045 and cmin < 1.0)
        m3_lit = f"{m3:.1f}" if m3 == int(m3) else f"{m3:g}"
        rows.append({
            "idx": idx, "m3": m3, "m3_lit": m3_lit,
            "name": f"O_{idx}({m3_lit})",
            "T": float(x["T"]),
            "gap": gapv, "gap_mult": (float(x["gap_mult"])
                                       if x.get("gap_mult") is not None else None),
            "rmin": rmin, "cmin": cmin, "bdot": float(x["bdot"]),
            "elliptic": ell, "passes": passes,
            "status": ("CERTIFIED" if (passes and key in cert_keys)
                       else ("not certified" if passes else "below threshold")),
        })
    passing = [r for r in rows if r["passes"]]
    rows.sort(key=lambda r: (r["m3"], r["idx"]))
    passing.sort(key=lambda r: (r["m3"], r["idx"]))
    return {
        "probe_rows": len(probe),
        "half_hits": sum(1 for x in probe if x.get("half_ok")),
        "screened": len(ext),
        "threshold_pass": len(passing),
        "certified_pass": sum(1 for r in passing if r["status"] == "CERTIFIED"),
        "passing": passing,
        "rows": rows,
    }


def load_o4_tol(certified):
    """The archived tol=1e-30 FAILED stage-4 run of O4(2.0) vs the final tol=1e-34 run."""
    attic_cert = ORBITS / "o4_m20" / "attic_tol1e-30" / "cert_o4_m20_FAILED_twist.json"
    attic_plan = ORBITS / "o4_m20" / "attic_tol1e-30" / "plan.json"
    if not attic_cert.exists():
        return None
    fa = json.loads(attic_cert.read_text())
    pa = json.loads(attic_plan.read_text())
    fa1 = fa["stages"]["1_existence"]
    fa4 = fa["stages"]["4_twist"]
    final = next(r for r in certified if r["tag"] == "o4_m20")
    return {
        "failed": {
            "tol": str(pa["tol"]), "steps": fa1["contour_steps"],
            "krawczyk_ratio": fa1["krawczyk_ratio_float"],
            "jet_radii": [num_hi(x) for x in fa1["jet_radii"]],
            "detD": [float(fa4["detD"][0]), float(fa4["detD"][1])],
            "detD_width": fa4["detD_width"],
            "twist_ok": bool(fa4["twist_ok"]),
            "verdict": fa["stage_verdicts"]["4_twist"],
            "cert_file": _rel(attic_cert), "plan_file": _rel(attic_plan),
        },
        "final": {
            "tol": str(final["plan"]["tol"]), "steps": final["steps"],
            "krawczyk_ratio": final["krawczyk_ratio"],
            "jet_radii": final["jet_radii"],
            "detD": final["detD"],
            "detD_width": final["detD_width"],
            "twist_ok": final["twist_ok"],
            "verdict": final["stage_verdicts"]["4_twist"],
            "cert_file": final["cert_file"], "plan_file": final["plan_file"],
        },
    }


# --- engine benchmark / regression --------------------------------------------
# Snapshot of the measured numbers in RESULTS_3D_MULTI.md (sections 1.2 and 1.4,
# taken 2026-12-20 at the time the five certificates were archived).  The step
# timings are also cross-checked against bench_4steps_py.json / bench_10steps_fast.json.

OPS_BENCH = [
    # label, python value, c value, unit, reported speedup
    ("series\\_ext arb, $N=40$", 227.0, 73.0, "ms", 3.1),
    ("series\\_ext acb, $M=44$", 153.0, 141.0, "ms", 1.1),
    ("fixed8, degree 1", 0.054, 0.034, "s", 1.61),
    ("fixed8, degree 2", 0.899, 0.373, "s", 2.41),
    ("fixed8, degree 3", 6.32, 2.36, "s", 2.67),
]

REGRESSION = [
    # part, intervals, bit-identical, display-digit match, max centre diff, max radius diff
    ("$D$ jet (3 layers)", 3762816, 3760358, 3762816, 0.0, 2.47e-32),
    ("yenc (8 endpoints)", 22944, 22944, 22944, 0.0, 0.0),
    ("diag (tube, deriv., end, tail)", 11472, 9947, 9947, 5.78e-48, 0.0),
    ("dist (min distance)", 2868, 2868, 2868, None, None),
]

REGRESSION_NOTES = {
    "steps": 2868,
    "reg_ten_step_rel_midpoint": 2.1e-57,
    "reg_tail_relative": 1.5e-8,
    "mullow_calls": 69033,
    "d1_s": 0.017, "d2_s": 0.26, "d3_s": 1.68, "mullow_s": 1.35, "tmat_s": 0.4,
}


def load_xcheck():
    """Maxima of the double-precision and 400-bit chart cross-checks (three_d_pilot)."""
    x8 = json.loads((PILOT / "xcheck8d_results.json").read_text())
    xh = json.loads((PILOT / "xcheck_hp_results.json").read_text())
    fl = json.loads((PILOT / "floquet6d_results.json").read_text())
    rhs = max(r["rhs_rel"] for r in x8)
    dr = max(r["traj_dr"] for r in x8)
    dv = max(r["traj_dv"] for r in x8)
    dl = max(r["traj_dL"] for r in x8)
    rel = max(r["worst_rel"] for r in xh)
    rows = [row for r in xh for row in r["rows"]]
    dH = max(r["dH"] for r in rows)
    dM = max(r["dMnorm"] for r in rows)
    return {"states_8d": len(x8), "states_hp": len(xh),
            "rhs_rel": rhs, "traj_dr": dr, "traj_dv": dv, "traj_dL": dl,
            "hp_rel": rel, "hp_dH": dH, "hp_dM": dM,
            "floquet_symplectic": fl["symplectic_residual"],
            "floquet_det_minus_1": fl["det_minus_1"]}


def load_bench():
    b4 = json.loads((ENG / "bench_4steps_py.json").read_text())
    b10 = json.loads((ENG / "bench_10steps_fast.json").read_text())
    steps = []
    for s in b4["steps"]:
        steps.append({"step": s["step"], "t_c": s["t_c"], "t_py": s["t_py"],
                      "speedup": s["t_py"] / s["t_c"]})
    t10 = [s["t_c"] for s in b10["steps"]]
    return {
        "ops": [{"label": lab, "python": py, "c": cc, "unit": u, "speedup": sp}
                for lab, py, cc, u, sp in OPS_BENCH],
        "steps": steps,
        "mean_t_c": b4["mean_t_c"],
        "mean_t_py": b4["mean_t_py"],
        "speedup_mean": b4["speedup"],
        "ten_step_c_mean": sum(t10) / len(t10),
        "ten_step_c_min": min(t10),
        "ten_step_c_max": max(t10),
        "regression": [{"part": p, "intervals": n, "bit_exact": b, "display": d,
                        "max_centre": c, "max_radius": r}
                       for p, n, b, d, c, r in REGRESSION],
        "regression_notes": REGRESSION_NOTES,
    }


# ----------------------------------------------------------------------------
# LaTeX fragments
# ----------------------------------------------------------------------------

def write(path: Path, text: str):
    path.write_text(text, encoding="utf-8")


def tex_name(r):
    return "$O_{" + str(r["idx"]) + "}(" + r["m3_lit"] + ")$"


def krein_tex(signs):
    return "(" + ",".join("+" if s > 0 else "-" for s in signs) + ")"


def build_orbit_tables(recs):
    # --- Table 1: identity and verdict
    lines = [r"\begin{tabular}{@{}l c r r r c c c@{}}", r"\toprule",
             r"orbit & $(m_1,m_2,m_3)$ & $\mu$ & $T$ & $E$ & crossings & verdict & ind.\ \textcircled{1} \\",
             r"\midrule"]
    for r in recs:
        lines.append(
            f"{tex_name(r)} & {r['mass_triple_tex']} & {sci(r['mu'], 3)} & "
            f"${fixed(r['T'], 9)}$ & ${fixed(r['energy'], 5)}$ & "
            f"{r['crossings']}/{r['interior_crossings']} & {r['verdict']} & {r['ind']['verdict']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_orbits.tex", "\n".join(lines) + "\n")

    # --- Table 2: stage 1
    lines = [r"\begin{tabular}{@{}l r c c r r r r c@{}}", r"\toprule",
             r"orbit & steps & box $r$ & chain $w$ & $K/r$ & $K/r$ at $T/2$ & max chain link & time tail & crossings \\",
             r"\midrule"]
    for r in recs:
        lines.append(
            f"{tex_name(r)} & {r['steps']} & {p10_from_str(r['radius'])} & {p10_from_str(r['chain_width'])} & "
            f"{sci(r['krawczyk_ratio'], 3, +1)} & {sci(r['half_krawczyk_ratio'], 3, +1)} & "
            f"{sci(r['max_chain_link'], 3, +1)} & {sci(r['time_tail_max'], 3, +1)} & "
            f"{r['crossings']}/{r['interior_crossings']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_stage1.tex", "\n".join(lines) + "\n")

    # --- Table 3: stages 2-3
    lines = [r"\begin{tabular}{@{}l c c c r r r@{}}", r"\toprule",
             r"orbit & $(\alpha_1,\alpha_2,\alpha_3)$ & $(s_1,s_2,s_3)$ & $\sigma$ & mult.\ gap & angle gap & quad.\ min \\",
             r"\midrule"]
    for r in recs:
        al = ",\\,".join(fixed(x, 6) for x in r["alpha"])
        ss = ",\\,".join(fixed(x, 6) for x in r["s"])
        lines.append(
            f"{tex_name(r)} & ${al}$ & ${ss}$ & {krein_tex(r['krein'])} & "
            f"{sci(r['min_multiplier_gap'], 3, -1)} & {sci(r['min_angle_gap'], 3, -1)} & "
            f"{fixed(r['quadratic_divisor_min'], 3)} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_stage23.tex", "\n".join(lines) + "\n")

    # --- Table 4: stage 4
    lines = [r"\begin{tabular}{@{}l l r r c@{}}", r"\toprule",
             r"orbit & $\det D$ interval & width & width$/|\det D|$ & twist \\",
             r"\midrule"]
    for r in recs:
        lo, hi = r["detD"]
        c = 0.5 * (lo + hi)
        rel = r["detD_width"] / abs(c)
        lines.append(
            f"{tex_name(r)} & {interval_sci(lo, hi)} & {sci(r['detD_width'], 2, +1)} & "
            f"{sci(rel, 2, +1)} & {'yes' if r['twist_ok'] else 'no'} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_stage4.tex", "\n".join(lines) + "\n")

    # --- Table 5: independent verifier
    lines = [r"\begin{tabular}{@{}l r r r r r r r c@{}}", r"\toprule",
             r"orbit & bits & steps & crossings & contraction & peak deviation & $K/r$ & $T/2$ $K/r$ & verdict \\",
             r"\midrule"]
    for r in recs:
        ind = r["ind"]
        lines.append(
            f"{tex_name(r)} & {ind['bits']} & {ind['steps']} & {ind['crossings']}/{ind['interior_crossings']} & "
            f"{sci(ind['contraction'], 3, +1)} & {sci(ind['peak_deviation'], 3, +1)} & "
            f"{sci(ind['K_ratio'], 3, +1)} & {sci(ind['half_K_ratio'], 3, +1)} & {ind['verdict']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_independent.tex", "\n".join(lines) + "\n")

    # --- Table 6: numerical parameters
    lines = [r"\begin{tabular}{@{}l c c r r r r c@{}}", r"\toprule",
             r"orbit & box $r$ & chain $w$ & prec.\ (bit) & terms $N$ & tail $M$ & tol & jet radii $(\rho_1,\rho_2,\rho_3)$ \\",
             r"\midrule"]
    for r in recs:
        jr = r["jet_radii"]
        jtxt = (f"${sci(jr[0], 2, +1)[1:-1]},\\,{sci(jr[1], 2, +1)[1:-1]},\\,{sci(jr[2], 2, +1)[1:-1]}$")
        lines.append(
            f"{tex_name(r)} & {p10_from_str(r['radius'])} & {p10_from_str(r['chain_width'])} & "
            f"{r['precision_bits']} & {r['time_terms']} & {r['plan']['M']} & "
            f"{p10_from_str(str(r['plan']['tol']))} & {jtxt} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_params.tex", "\n".join(lines) + "\n")


def build_candidate_table(cands):
    lines = [r"\begin{tabular}{@{}l r r r r r c@{}}", r"\toprule",
             r"orbit & $T$ (printed) & $\kappa$ & gap & $r_{\min}$ & $\dot b(0)$ & status \\",
             r"\midrule"]
    for c in cands:
        lines.append(
            f"{tex_name(c)} & {fixed(c['T'], 6)} & {fixed(c['cmin'], 4)} & "
            f"{fixed(c['gap'], 5)} & {fixed(c['rmin'], 4)} & {fixed(c['bdot'], 3)} & "
            f"{c['status']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_candidates.tex", "\n".join(lines) + "\n")


def exclusion_sets(cands):
    """Split the excluded (status 'out') candidates by the screening rule.

    A candidate passes the screen iff gap >= 0.004 and r_min > 0.045; the
    status 'out' is the complement.  Nothing here touches a pending tag.
    """
    out = [c for c in cands if c["status"] == "out"]
    gap_fail = [c for c in out if c["gap"] < 0.004]
    rmin_fail = [c for c in out if c["rmin"] <= 0.045]
    both = [c for c in out if c["gap"] < 0.004 and c["rmin"] <= 0.045]
    gap_only = [c for c in out if c["gap"] < 0.004 and c["rmin"] > 0.045]
    rmin_only = [c for c in out if c["gap"] >= 0.004 and c["rmin"] <= 0.045]
    return dict(out=out, gap_fail=gap_fail, rmin_fail=rmin_fail, both=both,
                gap_only=gap_only, rmin_only=rmin_only)


def build_excl_table(cands):
    """Table: accounting of the excluded candidates (screening boundaries)."""
    ex = exclusion_sets(cands)
    assert len(ex["out"]) == (len(ex["gap_fail"]) + len(ex["rmin_fail"])
                               - len(ex["both"]))
    assert len(ex["both"]) + len(ex["gap_only"]) + len(ex["rmin_only"]) == len(ex["out"])
    gmin = min(c["gap"] for c in ex["gap_fail"])
    gmax = max(c["gap"] for c in ex["gap_fail"])
    rmin = min(c["rmin"] for c in ex["rmin_fail"])
    rmax = max(c["rmin"] for c in ex["rmin_fail"])
    rows = [
        (r"gap $< 0.004$", len(ex["gap_fail"]), fixed(gmin, 5), fixed(gmax, 5)),
        (r"$r_{\min}\le 0.045$", len(ex["rmin_fail"]), fixed(rmin, 4), fixed(rmax, 4)),
        (r"both conditions", len(ex["both"]), "---", "---"),
        (r"gap only", len(ex["gap_only"]), "---", "---"),
        (r"$r_{\min}$ only", len(ex["rmin_only"]), "---", "---"),
    ]
    lines = [r"\begin{tabular}{@{}l r r r@{}}", r"\toprule",
             r"exclusion criterion & candidates & smallest & largest \\",
             r"\midrule"]
    for lab, n, a, b in rows:
        lines.append(f"{lab} & {n} & {a} & {b} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_excl.tex", "\n".join(lines) + "\n")


def build_bench_tables(bench):
    # --- operations
    lines = [r"\begin{tabular}{@{}l r r r@{}}", r"\toprule",
             r"operation & Python & C (\texttt{\_fast8d}) & speedup \\",
             r"\midrule"]
    for o in bench["ops"]:
        u = o["unit"]
        pyv = f"{o['python']:g}\\,{u}" if u == "ms" else f"{o['python']:.3f}\\,{u}"
        cv = f"{o['c']:g}\\,{u}" if u == "ms" else f"{o['c']:.3f}\\,{u}"
        lines.append(f"{o['label']} & {pyv} & {cv} & {o['speedup']:.2f}$\\times$ \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_bench_ops.tex", "\n".join(lines) + "\n")

    # --- step benchmark (piece8)
    lines = [r"\begin{tabular}{@{}r r r r@{}}", r"\toprule",
             r"step & C (s) & Python (s) & speedup \\",
             r"\midrule"]
    for s in bench["steps"]:
        lines.append(f"{s['step']} & {s['t_c']:.2f} & {s['t_py']:.2f} & {s['speedup']:.2f}$\\times$ \\\\")
    lines.append(f"mean & {bench['mean_t_c']:.3f} & {bench['mean_t_py']:.3f} & {bench['speedup_mean']:.2f}$\\times$ \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_bench_step.tex", "\n".join(lines) + "\n")

    # --- regression
    lines = [r"\begin{tabular}{@{}l r r r r r@{}}", r"\toprule",
             r"part & intervals & bit identical & display match & max centre diff & max radius diff \\",
             r"\midrule"]
    def _fmtdiff(v):
        return "---" if v is None else ("$0$" if v == 0 else sci(v, 2))
    for r in bench["regression"]:
        n1 = f"{r['intervals']:,}".replace(",", "{,}")
        n2 = f"{r['bit_exact']:,}".replace(",", "{,}")
        n3 = f"{r['display']:,}".replace(",", "{,}")
        lines.append(
            f"{r['part']} & {n1} & {n2} & {n3} & "
            f"{_fmtdiff(r['max_centre'])} & {_fmtdiff(r['max_radius'])} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_regression.tex", "\n".join(lines) + "\n")


def build_tol_table(tol):
    lines = [r"\begin{tabular}{@{}c r r l r c@{}}", r"\toprule",
             r"plan & steps & $K/r$ & 3rd jet radius $\rho_3$ & $\det D$ interval & stage 4 \\",
             r"\midrule"]
    for key in ("failed", "final"):
        if tol is None:
            continue
        d = tol[key]
        e = round(math.log10(float(d["tol"])))
        lines.append(
            f"tol $= 10^{{{e}}}$ & {d['steps']} & {sci(d['krawczyk_ratio'], 3, +1)} & "
            f"{sci(d['jet_radii'][2], 3)} & {interval_sci(d['detD'][0], d['detD'][1])} & {d['verdict']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_tol.tex", "\n".join(lines) + "\n")


# ----------------------------------------------------------------------------
# macros
# ----------------------------------------------------------------------------

def build_macros(recs, pending, cands, cat, bench, tol, xchk, ext=None):
    kr = [r["krawczyk_ratio"] for r in recs]
    hkr = [r["half_krawczyk_ratio"] for r in recs]
    steps = [r["steps"] for r in recs]
    link = [r["max_chain_link"] for r in recs]
    tail = [r["time_tail_max"] for r in recs]
    defect = [r["defect_norm"] for r in recs]
    ag = [r["min_angle_gap"] for r in recs]
    mg = [r["min_multiplier_gap"] for r in recs]
    qd = [r["quadratic_divisor_min"] for r in recs]
    det_abs = [min(abs(r["detD"][0]), abs(r["detD"][1])) for r in recs]
    detw = [r["detD_width"] for r in recs]
    detrel = [r["detD_width"] / abs(0.5 * (r["detD"][0] + r["detD"][1])) for r in recs]
    T = [r["T"] for r in recs]
    mu = [r["mu"] for r in recs]
    jr1 = [r["jet_radii"][0] for r in recs]
    jr2 = [r["jet_radii"][1] for r in recs]
    jr3 = [r["jet_radii"][2] for r in recs]
    ind = [r["ind"] for r in recs]
    contr = [x["contraction"] for x in ind]
    peak = [x["peak_deviation"] for x in ind]
    ikr = [x["K_ratio"] for x in ind]
    ihkr = [x["half_K_ratio"] for x in ind]
    istep = [x["steps"] for x in ind]
    ind_pass = sum(1 for x in ind if x["verdict"] == "PASS")
    cert = sum(1 for r in recs if r["verdict"] == "CERTIFIED")
    twok = sum(1 for r in recs if all(v == "PASS" for v in r["stage_verdicts"].values()))
    tw = [r["T_width"] for r in recs]
    tshift = [abs(r["T_minus_refined"]) for r in recs if r["T_minus_refined"] is not None]
    refined_res = [r["refined"]["hist_last"] for r in recs if r["refined"]["hist_last"] is not None]
    multiples = sum(1 for c in cands if c["status"] == "CERTIFIED")
    n_pend = sum(1 for c in cands if c["status"] == "pending")
    n_out = sum(1 for c in cands if c["status"] == "out")
    tol_ratio = None
    if tol is not None:
        tol_ratio = tol["failed"]["jet_radii"][2] / tol["final"]["jet_radii"][2]

    M = {
        "CntCertified": str(len(recs)),
        "CntCertPass": str(cert),
        "CntStagePass": str(twok),
        "CntIndepPass": str(ind_pass),
        "CntPending": str(n_pend),
        "CntCandidates": str(len(cands)),
        "CntCandCert": str(multiples),
        "CntCandOut": str(n_out),
        "SumSteps": f"{sum(steps):,}".replace(",", "{,}"),
        "MinSteps": str(min(steps)),
        "MaxSteps": str(max(steps)),
        "SumIndepSteps": f"{sum(istep):,}".replace(",", "{,}"),
        "MinIndepSteps": str(min(istep)),
        "MaxIndepSteps": str(max(istep)),
        "MinKr": sci(min(kr), 3, -1),
        "MaxKr": sci(max(kr), 3, +1),
        "MinHalfKr": sci(min(hkr), 3, -1),
        "MaxHalfKr": sci(max(hkr), 3, +1),
        "MinLink": sci(min(link), 3, -1),
        "MaxLink": sci(max(link), 3, +1),
        "MinTail": sci(min(tail), 2, -1),
        "MaxTail": sci(max(tail), 2, +1),
        "MinDefect": sci(min(defect), 3, -1),
        "MaxDefect": sci(max(defect), 3, +1),
        "MinAngleGap": sci(min(ag), 3, -1),
        "MaxAngleGap": sci(max(ag), 3, +1),
        "MinMultGap": sci(min(mg), 3, -1),
        "MaxMultGap": sci(max(mg), 3, +1),
        "MinQuad": fixed(min(qd), 3),
        "MaxQuad": fixed(max(qd), 3),
        "MinDetDAbs": fixed(min(det_abs), 3),
        "MaxDetDAbs": f"{max(det_abs):,.1f}".replace(",", "{,}"),
        "MaxDetDWidth": sci(max(detw), 3, +1),
        "MaxDetDRel": sci(max(detrel), 2, +1),
        "MinT": fixed(min(T), 3),
        "MaxT": fixed(max(T), 3),
        "MinMu": sci(min(mu), 3),
        "MaxMu": sci(max(mu), 3),
        "MaxJetOne": sci(max(jr1), 2, +1),
        "MaxJetTwo": sci(max(jr2), 2, +1),
        "MinJetThree": sci(min(jr3), 2, -1),
        "MaxJetThree": sci(max(jr3), 2, +1),
        "MaxDetDWidthAbs": sci(max(detw), 2, +1),
        "MaxTWidth": sci(max(tw), 2, +1),
        "MinTWidth": sci(min(tw), 2, -1),
        "MaxTShift": sci(max(tshift), 2, +1),
        "MinRefinedRes": sci(min(refined_res), 2, -1),
        "MaxRefinedRes": sci(max(refined_res), 2, +1),
        "MinContraction": sci(min(contr), 3, -1),
        "MaxContraction": sci(max(contr), 3, +1),
        "MinPeakDev": sci(min(peak), 3, -1),
        "MaxPeakDev": sci(max(peak), 3, +1),
        "MinIndepKr": sci(min(ikr), 3, -1),
        "MaxIndepKr": sci(max(ikr), 3, +1),
        "MinIndepHalfKr": sci(min(ihkr), 3, -1),
        "MaxIndepHalfKr": sci(max(ihkr), 3, +1),
        "CatRows": f"{cat['rows_total']:,}".replace(",", "{,}"),
        "CatStable": f"{cat['stable']:,}".replace(",", "{,}"),
        "CatUnstable": f"{cat['unstable']:,}".replace(",", "{,}"),
        "CatShort": str(cat["stable_T_lt_15"]),
        "CatHalf": str(cat["half_return_hits"]),
        "CatScreenRows": str(cat["screen15_rows"]),
        "PlanPrec": str(recs[0]["precision_bits"]) if recs else "200",
        "PlanTerms": str(recs[0]["time_terms"]) if recs else "40",
        "PlanTailTerms": str(recs[0]["plan"]["M"]) if recs else "44",
        "PlanSpace": sci(recs[0]["spatial_disc"], 1) if recs else "",
        "PlanHmax": "1/128",
        "IndepBits": str(ind[0]["bits"]) if ind else "235",
        "IndepOrder": str(ind[0]["order"]) if ind else "56",
        "IndepTangent": str(ind[0]["tangent_degree"]) if ind else "55",
        "MeanTC": fixed(bench["mean_t_c"], 2),
        "MeanTPy": fixed(bench["mean_t_py"], 2),
        "SpeedupStep": fixed(bench["speedup_mean"], 2),
        "MaxStepSpeedup": fixed(max(x["speedup"] for x in bench["steps"]), 2),
        "MeanTCten": fixed(bench["ten_step_c_mean"], 2),
        "TenMin": fixed(bench["ten_step_c_min"], 2),
        "TenMax": fixed(bench["ten_step_c_max"], 2),
        "RegIntervals": f"{bench['regression'][0]['intervals']:,}".replace(",", "{,}"),
        "RegBitExact": f"{bench['regression'][0]['bit_exact']:,}".replace(",", "{,}"),
        "RegDisplay": f"{bench['regression'][0]['display']:,}".replace(",", "{,}"),
        "RegMaxRad": sci(bench["regression"][0]["max_radius"], 2),
        "RegYenc": f"{bench['regression'][1]['intervals']:,}".replace(",", "{,}"),
        "RegDiag": f"{bench['regression'][2]['intervals']:,}".replace(",", "{,}"),
        "RegDiagExact": f"{bench['regression'][2]['bit_exact']:,}".replace(",", "{,}"),
        "RegDist": f"{bench['regression'][3]['intervals']:,}".replace(",", "{,}"),
        "RegTenStepRel": sci(bench["regression_notes"]["reg_ten_step_rel_midpoint"], 1),
        "RegTailRel": sci(bench["regression_notes"]["reg_tail_relative"], 1),
        "MullowCalls": f"{bench['regression_notes']['mullow_calls']:,}".replace(",", "{,}"),
        "MaxCmin": fixed(max(c["cmin"] for c in cands), 3),
        "MinGapCert": fixed(min(c["gap"] for c in cands if c["status"] in ("CERTIFIED", "pending")), 5),
        "MinRminCert": fixed(min(c["rmin"] for c in cands if c["status"] in ("CERTIFIED", "pending")), 4),
        "MinCminCert": fixed(min(c["cmin"] for c in cands if c["status"] in ("CERTIFIED", "pending")), 3),
        "MinCminCertified": fixed_down(min(c["cmin"] for c in cands if c["status"] == "CERTIFIED"), 3),
        "MaxCminCertified": fixed(max(c["cmin"] for c in cands if c["status"] == "CERTIFIED"), 3),
        "MinIndepDPhi": fixed(min(x["DPhi_minus_I_norm"] for x in ind), 2),
        "MaxIndepDPhi": fixed(max(x["DPhi_minus_I_norm"] for x in ind), 1),
        "MaxProveSec": fixed(max(x["seconds_prove"] for x in ind), 1),
        "MaxIndepDefect": sci(max(x["defect_max"] for x in ind), 2, +1),
        "MaxIndepTail": sci(max(x["time_tail_max"] for x in ind), 2, +1),
        "IndepSelftestMax": sci(max(x["selftest"]["field_expr_maxabs_float"] for x in ind), 2, +1),
        "SpeedupSeries": fixed(bench["ops"][0]["speedup"], 1),
        "SpeedupJetThree": fixed(bench["ops"][4]["speedup"], 2),
        "MaxSymGap": sci(max(r["symmetry_gap_max"] for r in recs), 2, +1),
        "MaxUniformRadius": sci(max(r["uniform_cubic_radius"] for r in recs), 2, +1),
        "XcheckTrajL": sci(xchk["traj_dL"], 2, +1),
        "FloquetSymp": sci(xchk["floquet_symplectic"], 2, +1),
        "FloquetDet": sci(xchk["floquet_det_minus_1"], 2, +1),
        "MinGapCertified": fixed_down(min(c["gap"] for c in cands if c["status"] == "CERTIFIED"), 5),
        "MinRminCertified": fixed_down(min(c["rmin"] for c in cands if c["status"] == "CERTIFIED"), 4),
        "XcheckRhs": sci(xchk["rhs_rel"], 2, +1),
        "XcheckDr": sci(xchk["traj_dr"], 2, +1),
        "XcheckDv": sci(xchk["traj_dv"], 2, +1),
        "XcheckHpRel": sci(xchk["hp_rel"], 1, +1),
        "XcheckHpD": sci(xchk["hp_dH"], 1, +1),
        "XcheckHpM": sci(xchk["hp_dM"], 1, +1),
    }
    # certified candidates that pass both screening thresholds (all certified
    # candidates except O7(1.9), whose r_min = 0.0446 is just below the filter)
    cert_pass = [c for c in cands if c["status"] == "CERTIFIED"
                 and c["gap"] >= 0.004 and c["rmin"] > 0.045]
    M.update({
        "CntCandCertPass": str(len(cert_pass)),
        "MinGapCertPass": fixed_down(min(c["gap"] for c in cert_pass), 5),
        "MinRminCertPass": fixed_down(min(c["rmin"] for c in cert_pass), 4),
        "MinCminCertPass": fixed_down(min(c["cmin"] for c in cert_pass), 3),
    })
    o7c = next(c for c in cands if (c["idx"], round(c["m3"], 6)) == (7, 1.9))
    M.update({
        "OsevenGap": fixed(o7c["gap"], 5),
        "OsevenRmin": fixed(o7c["rmin"], 4),
        "OsevenCap": fixed(o7c["cmin"], 4),
    })
    # per-orbit macros for the added orbits (O1(1.5), O7(1.9), O21(0.7), O36(0.9)); the
    # values are rounded table values of the certificate JSON
    by_tag = {r["tag"]: r for r in recs}
    for tg, pref in (("o1_m15", "Oone"), ("o7_m19", "Oseven"), ("o21_m07", "Otwoone"),
                     ("o36_m09", "Othreesix")):
        r = by_tag[tg]
        M.update({
            f"{pref}T": fixed(r["T"], 9),
            f"{pref}Mu": sci(r["mu"], 3),
            f"{pref}Steps": str(r["steps"]),
            f"{pref}Kr": sci(r["krawczyk_ratio"], 3, +1),
            f"{pref}HalfKr": sci(r["half_krawczyk_ratio"], 3, +1),
            f"{pref}JetOne": sci(r["jet_radii"][0], 2, +1),
            f"{pref}JetTwo": sci(r["jet_radii"][1], 2, +1),
            f"{pref}JetThree": sci(r["jet_radii"][2], 2, +1),
            f"{pref}DetLo": f"{math.floor(r['detD'][0] * 100) / 100:.2f}",
            f"{pref}DetHi": f"{math.ceil(r['detD'][1] * 100) / 100:.2f}",
            f"{pref}IndSteps": str(r["ind"]["steps"]),
            f"{pref}IndKr": sci(r["ind"]["K_ratio"], 3, +1),
            f"{pref}IndHalf": sci(r["ind"]["half_K_ratio"], 3, +1),
        })
    M["OsevenPeak"] = sci(by_tag["o7_m19"]["ind"]["peak_deviation"], 3, 0)
    M["OtwoonePeak"] = sci(by_tag["o21_m07"]["ind"]["peak_deviation"], 3, 0)
    M["OthreesixPeak"] = sci(by_tag["o36_m09"]["ind"]["peak_deviation"], 3, 0)
    if ext is not None:
        eby = {(r["idx"], round(r["m3"], 6)): r for r in ext["rows"]}

        def _ef(i, m, field, d=5):
            v = eby[(i, round(m, 6))][field]
            return fixed(v, d) if isinstance(v, float) else str(v)

        M.update({
            "ExtRows": str(ext["probe_rows"]),
            "ExtHalfHits": str(ext["half_hits"]),
            "ExtScreened": str(ext["screened"]),
            "ExtThresholdPass": str(ext["threshold_pass"]),
            "ExtCertified": str(ext["certified_pass"]),
            "ExtTwoOneGap": _ef(21, 0.7, "gap", 5),
            "ExtTwoOneRmin": _ef(21, 0.7, "rmin", 4),
            "ExtTwoOneCap": _ef(21, 0.7, "cmin", 3),
            "ExtThreeSixGap": _ef(36, 0.9, "gap", 5),
            "ExtThreeSixRmin": _ef(36, 0.9, "rmin", 4),
            "ExtThreeSixCap": _ef(36, 0.9, "cmin", 3),
            "ExtOneThreeGap": _ef(13, 0.9, "gap", 5),
            "ExtOneThreeRmin": _ef(13, 0.9, "rmin", 4),
            "ExtOneThreeCap": _ef(13, 0.9, "cmin", 3),
        })
    # screening-exclusion accounting (the excluded candidates only)
    ex = exclusion_sets(cands)
    out_all = ex["out"]
    M.update({
        "ExclTotal": str(len(out_all)),
        "ExclGapCount": str(len(ex["gap_fail"])),
        "ExclRminCount": str(len(ex["rmin_fail"])),
        "ExclBothCount": str(len(ex["both"])),
        "ExclGapOnlyCount": str(len(ex["gap_only"])),
        "ExclRminOnlyCount": str(len(ex["rmin_only"])),
        "ExclGapMin": fixed(min(c["gap"] for c in ex["gap_fail"]), 5),
        "ExclGapBelowMax": fixed(max(c["gap"] for c in ex["gap_fail"]), 5),
        "ExclRminMin": fixed(min(c["rmin"] for c in ex["rmin_fail"]), 4),
        "ExclRminBelowMax": fixed(max(c["rmin"] for c in ex["rmin_fail"]), 4),
        "ExclGapMax": fixed(max(c["gap"] for c in out_all), 5),
        "ExclRminMax": fixed(max(c["rmin"] for c in out_all), 4),
    })
    if tol is not None:
        M.update({
            "OfourThirtyDetLo": f"{math.floor(tol['failed']['detD'][0] * 1000) / 1000:.3f}",
            "OfourThirtyDetHi": f"{math.ceil(tol['failed']['detD'][1] * 1000) / 1000:.3f}",
            "OfourThirtyFourDetLo": f"{math.floor(tol['final']['detD'][0] * 100000) / 100000:.5f}",
            "OfourThirtyFourDetHi": f"{math.ceil(tol['final']['detD'][1] * 100000) / 100000:.5f}",
            "OfourAtTolThirtySteps": str(tol["failed"]["steps"]),
            "OfourAtTolThirtyFourSteps": str(tol["final"]["steps"]),
            "OfourAtTolThirtyKr": sci(tol["failed"]["krawczyk_ratio"], 3, +1),
            "OfourAtTolThirtyFourKr": sci(tol["final"]["krawczyk_ratio"], 3, +1),
            "OfourAtTolThirtyJet": fixed(tol["failed"]["jet_radii"][2], 2),
            "OfourAtTolThirtyFourJet": sci(tol["final"]["jet_radii"][2], 3),
            "OfourJetDrop": f"{tol_ratio:,.0f}".replace(",", "{,}"),
            "OfourAtTolThirtyDetW": fixed(tol["failed"]["detD_width"], 1),
            "OfourAtTolThirtyFourDetW": sci(tol["final"]["detD_width"], 3, +1),
        })
    lines = ["% AUTO-GENERATED by scripts/build_tables.py -- do not edit by hand.",
             "% Every value is parsed from the certificate / verifier JSON."]
    for k, v in M.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{em(v)}}}")
    write(TABLES / "macros.tex", "\n".join(lines) + "\n")
    return M


def main():
    recs, pending = load_orbits()
    cands = load_candidates(recs, pending)
    cat = load_catalog()
    bench = load_bench()
    xchk = load_xcheck()
    tol = load_o4_tol(recs)
    ext = load_extended(recs)
    (DATA / "summary_extended.json").write_text(
        json.dumps(ext, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_orbits.json").write_text(
        json.dumps(recs, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_candidates.json").write_text(
        json.dumps(cands, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_catalog.json").write_text(
        json.dumps(cat, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_bench.json").write_text(
        json.dumps(bench, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_tol.json").write_text(
        json.dumps(tol, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (DATA / "summary_xcheck.json").write_text(
        json.dumps(xchk, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    build_orbit_tables(recs)
    build_candidate_table(cands)
    build_excl_table(cands)
    build_bench_tables(bench)
    build_tol_table(tol)
    M = build_macros(recs, pending, cands, cat, bench, tol, xchk, ext)
    print(f"certified orbits: {len(recs)} {[r['name'] for r in recs]}; pending: {[p['name'] for p in pending]}")
    print(f"candidates: {len(cands)}; catalogue rows: {cat['rows_total']} (S {cat['stable']}, T<15 S {cat['stable_T_lt_15']})")
    print(f"extended screening: probe {ext['probe_rows']}, half hits {ext['half_hits']}, "
          f"screened {ext['screened']}, threshold pass {ext['threshold_pass']} "
          f"({[r['name'] + ':' + r['status'] for r in ext['passing']]})")
    for k, v in M.items():
        print(f"  {k} = {v}")


if __name__ == "__main__":
    main()
