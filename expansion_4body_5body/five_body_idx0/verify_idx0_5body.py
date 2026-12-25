#!/usr/bin/env python3
"""JSON-only audit of the certified unequal-mass 5-body orbit `idx0`
(4th-order KAM twist certificate: stages 1-4).

Reads the recorded stage files of candidate idx0 (fv = (0.6, 1, 1, 1.6),
tau = 16*pi = 50.265482) and re-checks the verdicts and the decisive
inequalities of the analytic proof chain from their raw endpoints:

  stage1_idx0.json               Krawczyk existence  (PASS, box inside, ratio < 1)
  stage23_idx0.json              stage 2 linear stability (6 elliptic pairs) and
                                 stage 3 order-4 non-resonance (1288 k-vectors)
  jet12_idx0_N98_v2_tail_steps.json  1048-step enclosed tail propagation
  stage4_idx0_N98.json           naive det(D) interval excludes 0 (twist PASS)
  stage4_idx0_N98_v2_sharp.json  sharp det(D) enclosure, det(I+E) width
  diag_alpha_idx0_v2.json        Rump roots inside the stage-2 lambda balls (6/6)

No engine source is imported or required; only Python 3 stdlib.
Exit 0 iff every check passes.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> int:
    checks = []

    def check(cond, name):
        checks.append((bool(cond), name))
        return bool(cond)

    s1 = json.loads((HERE / "stage1_idx0.json").read_text())
    s23 = json.loads((HERE / "stage23_idx0.json").read_text())
    s4 = json.loads((HERE / "stage4_idx0_N98.json").read_text())
    sh = json.loads((HERE / "stage4_idx0_N98_v2_sharp.json").read_text())
    dg = json.loads((HERE / "diag_alpha_idx0_v2.json").read_text())
    tail = json.loads((HERE / "jet12_idx0_N98_v2_tail_steps.json").read_text())

    # ---- stage 1: existence (Krawczyk) -------------------------------------
    check(s1.get("verdict") == "PASS" and s1.get("inside") is True,
          "stage1 Krawczyk verdict PASS and box inside")
    check(s1.get("ratio_bound_max", 1.0) < 1.0,
          "stage1 Krawczyk contraction ratio_max < 1")

    # ---- stage 2: linear stability; stage 3: order-4 non-resonance -------
    check(s23.get("verdict_stage2") == "PASS" and s23.get("n_alphas") == 6,
          "stage2 PASS: six elliptic multiplier pairs")
    check(s23.get("verdict_stage3") == "PASS"
          and s23.get("stage3_nonresonant_order4") is True
          and s23.get("stage3_resonant_ks") == []
          and s23.get("n_k_tested") == 1288,
          "stage3 PASS: order-4 non-resonance over 1288 k-vectors, 0 resonant")

    # ---- stage 4 tail: enclosed time-tail propagation --------------------
    n = s4["integration"]["steps"]
    check(len(tail) == n == s4["tail_closure"]["n_steps"],
          "tail steps == integration steps == %d" % n)
    e1 = max(r["E"][0] for r in tail)
    e2 = max(r["E"][1] for r in tail)
    e3 = max(r["E"][2] for r in tail)
    check(e3 < 1e-20, "tail E3 max %.3e < 1e-20" % e3)
    check(e1 < 1e-40 and e2 < 1e-30, "tail E1/E2 max %.3e / %.3e" % (e1, e2))

    # ---- stage 4: Birkhoff twist, naive det(D) interval -------------------
    tw = s4["twist"]
    check(s4.get("verdict") == "PASS" and tw.get("twist_ok") is True,
          "stage4 naive verdict PASS (twist_ok)")
    det0 = tw["detD_float"]
    w = tw["detD_width"]
    check(tw.get("contains_zero") is False and abs(det0) > 1e4 * w,
          "naive det(D) = %.6e +/- %.3e excludes 0 (|det| > 1e4 x half-width)"
          % (det0, w))
    check(w / abs(det0) < 1e-4,
          "naive det(D) relative half-width %.3e < 1e-4" % (w / abs(det0)))
    dwm = max(max(r) for r in tw["D_width"])
    check(dwm < 1.0, "max D entry half-width %.3e < 1" % dwm)

    # ---- stage 4: sharp determinant enclosure ----------------------------
    dsc = sh["twist"]["detD_sharp"]
    lo, hi = dsc["detD_sharp_interval"]
    check(sh.get("verdict") == "PASS (sharp det)"
          and sh["twist"].get("twist_ok_sharp") is True,
          "stage4 sharp verdict PASS (sharp det)")
    check(lo < hi and (hi < 0 or lo > 0) and dsc.get("contains_zero") is False,
          "sharp det(D) interval [%.6e, %.6e] excludes 0" % (lo, hi))
    check(dsc["det_IplusE_width"] < 1e-4,
          "sharp det(I+E) width %.3e < 1e-4" % dsc["det_IplusE_width"])

    # ---- linear / alpha consistency diagnosis ----------------------------
    ls = s4["linear_spectrum"]
    check(ls.get("rump_root_in_stage2_lambda_ball") is True,
          "Rump roots inside stage-2 lambda balls")
    check(ls.get("krein_signs") == [1] * 6,
          "Krein signs all +1 (6 pairs)")
    pairs = dg.get("pairs", [])
    check(len(pairs) == 6
          and all(p.get("overlap") and p.get("rump_in_stage2") for p in pairs),
          "alpha diagnosis: overlap 6/6, Rump subset of stage2 6/6")
    trial_a = [t for t in dg.get("trials", []) if t.get("trial") == "A_rump_lambda"]
    check(bool(trial_a) and trial_a[0].get("ok") is True
          and trial_a[0].get("twist_ok") is True
          and trial_a[0].get("contains_zero") is False,
          "alpha diagnosis trial A (Rump lambda) twist PASS")

    npass = sum(1 for ok, _ in checks if ok)
    print("== 5-body idx0 (fv=(0.6,1,1,1.6), tau=16*pi): %d/%d checks pass"
          % (npass, len(checks)))
    for ok, name in checks:
        if not ok:
            print("   FAIL:", name)
    print("ALL CHECKS PASS" if npass == len(checks) else "SOME CHECKS FAILED")
    return 0 if npass == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
