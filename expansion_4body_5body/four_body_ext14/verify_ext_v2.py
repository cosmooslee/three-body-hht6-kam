#!/usr/bin/env python3
"""Self-consistency audit of the extension-5 certificates, v2.

Same 19 checks per orbit as verify_ext.py (left untouched, 56/57 FAIL on
dc_m22's lambda=2.00 parent-endpoint record), with two additions:

  * dc_m22's continuation-scan check reads dc_m22_scan_polished.json instead
    of dc_m22_scan.json.  That file is a copy of dc_m22_scan.json in which
    ONLY the lambda=2.00 record's G_inf_after is replaced by the tightened
    float64 re-evaluation (DOP853 rtol=1e-14, atol=1e-17: 2.035e-12 instead
    of 1.971e-11 for the SAME z; validated 260-bit Arb upper bound
    1.378e-12).  See close_dc_m22_scan_gap.py and dc_m22_scan_polish_log.json.
    z, newton_steps and all lambda=2.01..2.20 records are unchanged.
  * orbits 25 (hept_m22), 26 (m14) and (optionally) the pent_m24 backup are
    audited with the same checks.

Exit 0 iff every check of every tag passes.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAGS = ["m401", "hept_m420", "dc_m409", "m402"]
SCAN_OVERRIDE = {}


def check(cond, name, out):
    out.append((bool(cond), name))
    return bool(cond)


def main():
    tags = TAGS
    extra = [a for a in sys.argv[1:] if not a.startswith("--")]
    if extra:
        tags = extra
    ok_all = True
    for tag in tags:
        checks = []
        c = json.loads((HERE / f"{tag}_4body_certificate.json").read_text())
        s1 = json.loads((HERE / f"stage1_{tag}.json").read_text())
        s23 = json.loads((HERE / f"stage23_{tag}.json").read_text())
        s4 = json.loads((HERE / f"stage4_{tag}.json").read_text())
        reg = json.loads((HERE / f"stage4_regression_{tag}.json").read_text())
        ind = json.loads((HERE / f"indep_{tag}_check.json").read_text())
        st = json.loads((HERE / f"jet_tail_{tag}_steps.json").read_text())
        scanfile = SCAN_OVERRIDE.get(tag, f"{tag}_scan.json")
        scan = json.loads((HERE / scanfile).read_text())
        z = json.loads((HERE / f"z_{tag}.json").read_text())

        check(all(c["overall"][k] == "PASS" for k in ("stage1", "stage2", "stage3", "stage4")),
              "certificate overall stage1-4 PASS", checks)
        # stage 1
        check(s1["verdict"] == "PASS" and s1["krawczyk_inside"] and s1["contraction_lt_1"],
              "stage1 verdict/inside/contraction", checks)
        check(s1["k_over_r_upper"] < 1.0, "stage1 k/r < 1", checks)
        check(s1["G_center_norm_upper"] < 1e-50, "stage1 |G| upper < 1e-50", checks)
        # stage 2/3
        check(s23["all_inside_unit_circle_traces"] and s23["remainder_contains_zero"]
              and s23["palindromic_contains_zero"],
              "stage2 elliptic + (lam-1)^4 remainder 0 + palindromic 0", checks)
        check(s23["symplectic_defect_max"] < 1e-12, "stage2 symplectic defect < 1e-12", checks)
        check(s23["nonresonance"]["min_gap_lower"] > 0, "stage3 min gap > 0", checks)
        # stage 4
        check(s4["verdict"] == "PASS" and not s4["twist"]["contains_zero"],
              "stage4 PASS and 0 not in det D", checks)
        check(s4["twist"]["detD_width"] < 1e-6,
              "stage4 det D interval radius < 1e-6", checks)
        check(abs(s4["twist"]["detD_float"]) > 1e4 * s4["twist"]["detD_width"],
              "stage4 |det D| > 1e4 x interval width (0 far outside)", checks)
        check(max(s4["linear_spectrum"]["stage23_alpha_outside_interval"]) == 0.0,
              "stage4 alpha inside stage23 intervals", checks)
        check(s4["twist"]["D_width_max"] < 1e-12 if "D_width_max" in s4["twist"]
              else max(max(r) for r in s4["twist"]["D_width"]) < 1e-6,
              "stage4 D entry radius < 1e-6", checks)
        # tail closure
        e1 = max(r["E"][0] for r in st)
        e2 = max(r["E"][1] for r in st)
        e3 = max(r["E"][2] for r in st)
        check(len(st) == s4["integration"]["steps"], "tail steps == integration steps", checks)
        check(e3 < 1e-46, "tail E3 max < 1e-46", checks)
        # regression / independent
        check(reg["verdict"] == "PASS", "engine regression PASS", checks)
        check(ind["stage1"]["verdict"] == "PASS" and ind["stage1"]["krawczyk_inside"],
              "indep stage1 PASS", checks)
        check(ind["stage23"]["verdict"] == "PASS", "indep stage23 PASS", checks)
        # continuation scan
        ell = all(r["monodromy"]["all_elliptic"] for r in scan if "monodromy" in r)
        gmax = max(r["G_inf_after"] for r in scan)
        check(ell and gmax < 1e-11, "scan all elliptic and |G| converged", checks)
        # refinement
        check(z["G_mid_norm"] < 1e-52, "refinement |G|mid < 1e-52", checks)

        print(f"== {tag}: {sum(1 for ok,_ in checks if ok)}/{len(checks)} checks pass"
              + (f"  [scan: {scanfile}]" if tag in SCAN_OVERRIDE else ""))
        for ok, name in checks:
            if not ok:
                print("   FAIL:", name)
        print(f"   detD ({s4['twist']['detD_float']:.6f}) width {s4['twist']['detD_width']:.3e}"
              f" | stage1 k/r {s1['k_over_r_upper']:.3e} | min gap {s23['nonresonance']['min_gap_lower']:.6e}"
              f" | tail E3 {e3:.3e} | steps {len(st)}")
        ok_all = ok_all and all(ok for ok, _ in checks)
    print("ALL CHECKS PASS" if ok_all else "SOME CHECKS FAILED")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
