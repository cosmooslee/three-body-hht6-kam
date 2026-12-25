#!/usr/bin/env python3
"""Collect the independent verification results for idx6 into one summary JSON
(compares independent 20D/16D stage1-3 run, the fixed-B0 residual check, and the
reproducibility/symplectic-midpoint checks against the certified artifacts)."""
from __future__ import annotations
import json
from pathlib import Path
from flint import arb

HERE = Path(__file__).resolve().parent


def main():
    out = {}
    s1 = json.loads((HERE / "indep5u_idx6_stage1.json").read_text())
    p1 = json.loads((HERE / "stage1_idx6.json").read_text())
    ours = [arb(x) for x in s1["E"]]
    prod = [arb(x) for x in p1["E"]]
    out["stage1_independent"] = dict(
        ours_verdict=s1["verdict"], producer_verdict=p1["verdict"],
        ours_normE=s1["normE"], producer_normE=p1["normE"],
        ours_ratio_bound_max=s1["ratio_bound_max"], producer_ratio_bound_max=p1["ratio_bound_max"],
        ours_inside=s1["inside"], producer_inside=p1["inside"],
        ours_new_r=s1["new_r"], producer_new_r=p1["new_r"],
        E_interval_overlap_count=int(sum(ours[i].overlaps(prod[i]) for i in range(18))),
        E_ours_abs=[float(x.abs_upper()) for x in ours],
        E_producer_abs=[float(x.abs_upper()) for x in prod],
        box_radius=s1["box_radius"], ours_steps=s1["steps"],
        ours_C_cond=s1["C_norm_cond"], producer_C_cond=p1.get("diag", {}).get("condJ") if isinstance(p1.get("diag"), dict) else None,
        note=("independent 20D Cartesian flow (acb_series Picard, M=40, h=1/20, 235 bit); "
              "same 18D system data (cert_setup_idx6.json). Both PASS; the independent enclosure "
              "is much tighter (normE 8.1e-6 vs 0.155, new_r 5.2e-27 vs 3.9e-22)"),
    )
    s23 = json.loads((HERE / "indep5u_idx6_stage23.json").read_text())
    p23 = json.loads((HERE / "stage23_idx6.json").read_text())
    alpha_cmp = []
    for i in range(6):
        a_lo = arb(s23["alpha_intervals"][i][0]); a_hi = arb(s23["alpha_intervals"][i][1])
        p_lo = arb(p23["alpha_intervals"][i][0]); p_hi = arb(p23["alpha_intervals"][i][1])
        ours_a = arb((a_lo.mid() + a_hi.mid()) / 2, abs(a_hi.mid() - a_lo.mid()) / 2)
        prod_a = arb((p_lo.mid() + p_hi.mid()) / 2, abs(p_hi.mid() - p_lo.mid()) / 2)
        alpha_cmp.append(dict(
            i=i, ours_lo=str(a_lo), ours_hi=str(a_hi),
            ours_mid=float(ours_a.mid()), ours_rad=float(ours_a.rad()),
            prod_mid=p23["alpha_float"][i], prod_rad=float(prod_a.rad()),
            overlap=bool(ours_a.overlaps(prod_a)),
            prod_contained_in_ours=bool(ours_a.contains(prod_a.lower()) and ours_a.contains(prod_a.upper())),
            mid_diff=abs(float(ours_a.mid()) - p23["alpha_float"][i]),
        ))
    out["stage23_independent"] = dict(
        ours_steps=s23["steps"], ours_verdict_stage2=s23["verdict_stage2"],
        ours_verdict_stage3=s23["verdict_stage3"],
        producer_verdict_stage2=p23["verdict_stage2"], producer_verdict_stage3=p23["verdict_stage3"],
        ours_M16_width_max=s23["M16_width_max"], ours_R12_width_max=s23["R12_width_max"],
        ours_Bblk_width_max=s23["Bblk_width_max"],
        producer_M_width_max=p23["M_width_max"], producer_R_width_max=p23["R_width_max"],
        producer_Bblk_width_max=p23["Bblk_width_max"],
        ours_symplectic16_max=s23["symplectic16_max"], ours_symplectic16_contains_zero=s23["symplectic16_contains_zero"],
        ours_symplectic12_max=s23["symplectic12_max"], ours_symplectic12_contains_zero=s23["symplectic12_contains_zero"],
        producer_symplectic_defect_max=p23["symplectic_defect_max"],
        ours_S_pd=s23["S_positive_definite"], ours_S_margin_min=min(x["margin"] for x in s23["S_margins"]),
        producer_S_margin_min=min(x["margin"] for x in p23["S_diag_dominant"]),
        ours_disks_disjoint=s23["disks_disjoint"], ours_disk_ratio=s23["disk_min_separation_ratio_lower"],
        producer_disk_ratio=p23["disk_min_separation_ratio_lower"],
        alpha_compare=alpha_cmp,
        stage3_ours=s23["stage3_worst"], stage3_producer=p23["stage3_worst"],
        stage3_n_k=s23["n_k_tested"], stage3_resonant_ks=s23["stage3_resonant_ks"],
        note=("independent 20D Cartesian validated Taylor + 16D chart; own reduction, Cayley-S, "
              "Gershgorin disks and stage-3 enumeration. alpha mids agree with the producer to "
              "float64 precision (~1e-16), intervals overlap; stage-3 worst k identical."),
    )
    v = json.loads((HERE / "verify_fixedB0_idx6.json").read_text())
    out["fixedB0_residual"] = dict(
        delta_max_upper=v["B0_residual"]["delta_max_upper"],
        lin_diag_dev_from_stage4=v["B0_residual"]["lin_diag_dev_from_stage4"],
        quadratic_divisor_min=v["B0_residual"]["quadratic_divisor_min"],
        ratio_delta_over_divisor=v["B0_residual"]["ratio_delta_over_divisor"],
        neumann_q_bound=v["B0_residual"]["neumann_q_bound"],
        neumann_tail_ball=v["B0_residual"]["neumann_tail_ball"],
        baseline_detD_width=v["B0_residual"]["baseline_stage4_detD_width"],
        residual_propagated_detD=v["B0_residual"]["residual_propagated_detD"],
        residual_propagated_detD_width=v["B0_residual"]["residual_propagated_detD_width"],
        residual_propagated_contains_zero=v["B0_residual"]["residual_propagated_contains_zero"],
        width_ratio=v["B0_residual"]["width_ratio"],
        delta_inflation_sensitivity=v["B0_residual"]["delta_inflation_sensitivity"],
        phase_gauge=v.get("B0_residual_phase_gauge"),
        sanity_zero_delta_contained_in_stage4=v["B0_residual"]["sanity_zero_delta_contained_in_stage4_interval"],
        sanity_zero_delta_float_diff=v["B0_residual"]["sanity_zero_delta_float_diff"],
        baseline_consistency=v["B0_residual"]["baseline_consistency"],
        twist_offdiag_gap_ok=v["B0_residual"]["twist_offdiag_gap_ok"],
        D_width_max_residual_propagated=v["B0_residual"]["D_width_max_residual_propagated"],
    )
    out["reproducibility"] = v["reproducibility"]
    out["symplectic_midpoint"] = v["symplectic_residual"]
    smp = HERE / "verify_symplectic_midpoint_idx6.json"
    if smp.exists():
        out["symplectic_midpoint_source"] = json.loads(smp.read_text())
    (HERE / "indep5u_idx6_summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: (v if k != "stage23_independent" else {kk: vv for kk, vv in v.items() if kk != "alpha_compare"})
                      for k, v in out.items() if k not in ("fixedB0_residual", "symplectic_midpoint")}, indent=1)[:5000])


if __name__ == "__main__":
    main()
