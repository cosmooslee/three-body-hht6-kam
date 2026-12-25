#!/usr/bin/env python3
"""JSON-only audit of the independent 20D/16D re-verification (stages 1-3)
for ALL SEVEN certified unequal-mass five-body orbits.

The seven orbits are idx6, C4, idx2, idx3, idx1, idx5 (artifacts in this
folder, ``five_body_all7_indep/``) and idx0 (artifacts in the sibling folder
``../five_body_idx0/``).  For every orbit this audit re-checks the recorded
independent-verification outputs from their raw fields:

  indep5u_<orbit>_result.json   conclusion.all_pass == true and the six
                                stage verdicts == "PASS"   (C4, idx2, idx3,
                                idx1, idx5, idx0)
  indep5u_idx6_summary.json     idx6 has no result JSON; its compare summary
                                must give stage1_independent.ours_verdict
                                == "PASS" and stage23_independent
                                .ours_verdict_stage2 / _stage3 == "PASS"
                                (a derived all_pass = true)
  indep5u_<orbit>_stage1.json   verdict == "PASS", inside == True,
                                ratio_bound_max < 1
  indep5u_<orbit>_stage23.json  verdict_stage2 == "PASS",
                                verdict_stage3 == "PASS", n_alphas == 6,
                                S_positive_definite == True,
                                disks_disjoint == True,
                                stage3_nonresonant_order4 == True,
                                stage3_resonant_ks == [], n_k_tested == 1288

No producer module is imported; only Python 3 stdlib.
Exit 0 iff every check for all seven orbits passes.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
IDX0_DIR = HERE.parent / "five_body_idx0"

# (display name, directory, result/summary filename, file tag)
ORBITS = [
    ("idx6", HERE, "indep5u_idx6_summary.json", "idx6"),
    ("C4", HERE, "indep5u_c4_result.json", "c4"),
    ("idx2", HERE, "indep5u_idx2_result.json", "idx2"),
    ("idx3", HERE, "indep5u_idx3_result.json", "idx3"),
    ("idx1", HERE, "indep5u_idx1_result.json", "idx1"),
    ("idx5", HERE, "indep5u_idx5_result.json", "idx5"),
    ("idx0", IDX0_DIR, "indep5u_idx0_result.json", "idx0"),
]

CONCLUSION_KEYS = (
    "stage1_ours", "stage1_producer",
    "stage2_ours", "stage2_producer",
    "stage3_ours", "stage3_producer",
)


def main() -> int:
    checks = []

    def check(cond, name):
        checks.append((bool(cond), name))
        return bool(cond)

    print("== five-body independent 20D/16D re-verification audit: 7 orbits")
    print("   (idx6, C4, idx2, idx3, idx1, idx5, idx0; stages 1-3)")
    orbit_pass = 0

    for name, base, result_file, tag in ORBITS:
        before = len(checks)
        result_path = base / result_file
        s1_path = base / f"indep5u_{tag}_stage1.json"
        s23_path = base / f"indep5u_{tag}_stage23.json"

        for p in (result_path, s1_path, s23_path):
            check(p.exists(), "%s: file exists %s" % (name, p.name))
        if not all(p.exists() for p in (result_path, s1_path, s23_path)):
            print("  %-4s FAIL  (missing artifact files)" % name)
            continue

        res = json.loads(result_path.read_text())
        s1 = json.loads(s1_path.read_text())
        s23 = json.loads(s23_path.read_text())

        # ---- recorded conclusion: all_pass == true ----------------------
        if tag == "idx6":
            s1i = res.get("stage1_independent", {})
            s23i = res.get("stage23_independent", {})
            all_pass = (
                s1i.get("ours_verdict") == "PASS"
                and s23i.get("ours_verdict_stage2") == "PASS"
                and s23i.get("ours_verdict_stage3") == "PASS"
            )
            check(all_pass,
                  "%s: summary stage1/stage2/stage3 ours verdicts all PASS "
                  "(derived all_pass=true; no result JSON for idx6)" % name)
        else:
            concl = res.get("conclusion", {})
            all_pass = concl.get("all_pass") is True
            check(all_pass, "%s: conclusion.all_pass == true" % name)
            check(all(concl.get(k) == "PASS" for k in CONCLUSION_KEYS),
                  "%s: conclusion six stage verdicts all PASS" % name)

        # ---- raw stage 1 file -------------------------------------------
        check(s1.get("verdict") == "PASS",
              "%s: stage1 verifier verdict == PASS" % name)
        check(s1.get("inside") is True,
              "%s: stage1 K is inside the interval enclosure" % name)
        rb = s1.get("ratio_bound_max")
        check(isinstance(rb, (int, float)) and rb < 1.0,
              "%s: stage1 ratio_bound_max %.3e < 1" % (name, rb))

        # ---- raw stage 23 file ------------------------------------------
        check(s23.get("verdict_stage2") == "PASS",
              "%s: stage2 verdict == PASS" % name)
        check(s23.get("verdict_stage3") == "PASS",
              "%s: stage3 verdict == PASS" % name)
        check(s23.get("n_alphas") == 6,
              "%s: stage2 n_alphas == 6 (six elliptic pairs)" % name)
        check(s23.get("S_positive_definite") is True,
              "%s: stage2 S positive definite" % name)
        check(s23.get("disks_disjoint") is True,
              "%s: stage2 Gershgorin disks disjoint" % name)
        check(s23.get("stage3_nonresonant_order4") is True
              and s23.get("stage3_resonant_ks") == []
              and s23.get("n_k_tested") == 1288,
              "%s: stage3 non-resonant over 1288 k-vectors, 0 resonant" % name)

        ok = all(c for c, _ in checks[before:])
        if ok:
            orbit_pass += 1
            gap = s23.get("stage3_worst", {}).get("gap")
            print("  %-4s PASS  all_pass=true  normE %.3e  ratio %.3e  "
                  "new_r %.3e  alpha 6/6  min gap %.5e"
                  % (name, s1.get("normE", float("nan")),
                     rb if rb is not None else float("nan"),
                     s1.get("new_r", float("nan")),
                     gap if gap is not None else float("nan")))
        else:
            print("  %-4s FAIL" % name)

    npass = sum(1 for ok, _ in checks if ok)
    print("== orbits PASS: %d/7   checks: %d/%d" % (orbit_pass, npass, len(checks)))
    for ok, cname in checks:
        if not ok:
            print("   FAIL:", cname)
    good = orbit_pass == 7 and npass == len(checks)
    print("7/7 orbits PASS - ALL CHECKS PASS" if good else "SOME CHECKS FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
