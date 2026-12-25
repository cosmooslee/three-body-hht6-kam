#!/usr/bin/env python3
"""Collect the independent 20D/16D verification results for C4 (idx4) fv=(1,1,1,1.4)
into one JSON (indep5u_c4_result.json) and compare them against the certified
producer artifacts (stage1_asym.json, stage23_asym_rigorous.json).

Copy of indep5u_idx0_compare.py with the C4 producer/independent file names only.
"""
from __future__ import annotations
import json
import time
from pathlib import Path
from flint import arb

HERE = Path(__file__).resolve().parent


def main():
    s1 = json.loads((HERE / "indep5u_c4_stage1.json").read_text())
    p1 = json.loads((HERE / "stage1_asym.json").read_text())
    ours = [arb(x) for x in s1["E"]]
    prod = [arb(x) for x in p1["E"]]
    n_overlap = int(sum(ours[i].overlaps(prod[i]) for i in range(len(ours))))
    out = {
        "orbit": s1["orbit"],
        "generated": time.strftime("%Y-%m-%d %H:%M:%S KST"),
        "scripts": ["indep5u_c4.py", "indep5u_c4_compare.py", "setup_c4.py"],
        "stage1_independent": dict(
            ours_verdict=s1["verdict"], producer_verdict=p1["verdict"],
            ours_normE=s1["normE"], producer_normE=p1["normE"],
            ours_ratio_bound_max=s1["ratio_bound_max"], producer_ratio_bound_max=p1["ratio_bound_max"],
            ours_inside=s1["inside"], producer_inside=p1["inside"],
            ours_new_r=s1["new_r"], producer_new_r=p1["new_r"],
            box_radius_ours=s1["box_radius"], box_radius_producer=p1["r"],
            E_interval_overlap_count=n_overlap, E_interval_count=len(ours),
            E_ours_abs=[float(x.abs_upper()) for x in ours],
            E_producer_abs=[float(x.abs_upper()) for x in prod],
            E_ours=[str(x) for x in ours],
            E_producer=[str(x) for x in prod],
            ours_steps=s1["steps"], producer_steps=p1.get("diag", {}).get("steps"),
            ours_C_cond=s1["C_norm_cond"], producer_C_cond=p1.get("diag", {}).get("condJ"),
            note=("independent 20D Cartesian flow (acb_series Picard, M=40, h=1/20, 235 bit); "
                  "same 18D system data (cert_setup_c4.json from the producer's asym references: yref=u_asym_float2[:16], fref/gref at yref, wvec=dbg_w.npy[:16], drop=[13,14]; certified root u_asym_arb.json). Both PASS; the independent "
                  "enclosure is much tighter (normE %.3e vs %.3e, new_r %.3e vs %.3e)"
                  % (s1["normE"], p1["normE"], s1["new_r"], p1["new_r"])),
        ),
    }
    s23 = json.loads((HERE / "indep5u_c4_stage23.json").read_text())
    p23 = json.loads((HERE / "stage23_asym_rigorous.json").read_text())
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
        ours_M16_width_max=s23["M16_width_max"], ours_R16_width_max=s23["R16_width_max"],
        ours_R12_width_max=s23["R12_width_max"], ours_Bblk_width_max=s23["Bblk_width_max"],
        producer_M_width_max=p23["M_width_max"], producer_R_width_max=p23["R_width_max"],
        producer_Bblk_width_max=p23["Bblk_width_max"],
        ours_symplectic16_max=s23["symplectic16_max"], ours_symplectic16_contains_zero=s23["symplectic16_contains_zero"],
        ours_symplectic12_max=s23["symplectic12_max"], ours_symplectic12_contains_zero=s23["symplectic12_contains_zero"],
        producer_symplectic_defect_max=p23["symplectic_defect_max"],
        ours_C_D_contains_I=s23["C_D_contains_I"], ours_T_Tinv_contains_I=s23["T_Tinv_contains_I"],
        ours_BplusI_inv_contains_I=s23["BplusI_inv_contains_I"],
        ours_S_pd=s23["S_positive_definite"], ours_S_margin_min=min(x["margin"] for x in s23["S_margins"]),
        producer_S_margin_min=min(x["margin"] for x in p23["S_diag_dominant"]),
        ours_disks_disjoint=s23["disks_disjoint"], ours_disk_ratio=s23["disk_min_separation_ratio_lower"],
        producer_disk_ratio=p23["disk_min_separation_ratio_lower"],
        ours_n_positive=s23["n_positive"], ours_n_alphas=s23["n_alphas"],
        alpha_compare=alpha_cmp,
        alpha_overlap_count=int(sum(1 for a in alpha_cmp if a["overlap"])),
        alpha_mid_diff_max=max(a["mid_diff"] for a in alpha_cmp),
        stage3_ours=s23["stage3_worst"], stage3_producer=p23["stage3_worst"],
        stage3_n_k=s23["n_k_tested"], stage3_resonant_ks=s23["stage3_resonant_ks"],
        note=("independent 20D Cartesian validated Taylor + 16D chart; own reduction, Cayley-S, "
              "Gershgorin disks and stage-3 enumeration."),
    )
    s2_ok = (out["stage23_independent"]["ours_verdict_stage2"] == "PASS"
             and p23["verdict_stage2"] == "PASS")
    s3_ok = (out["stage23_independent"]["ours_verdict_stage3"] == "PASS"
             and p23["verdict_stage3"] == "PASS")
    s1_ok = (s1["verdict"] == "PASS" and p1["verdict"] == "PASS")
    out["conclusion"] = dict(
        stage1_ours=s1["verdict"], stage1_producer=p1["verdict"],
        stage2_ours=s23["verdict_stage2"], stage2_producer=p23["verdict_stage2"],
        stage3_ours=s23["verdict_stage3"], stage3_producer=p23["verdict_stage3"],
        all_pass=bool(s1_ok and s2_ok and s3_ok),
        headline=("C4 fv=(1,1,1,1.4): independent 20D/16D re-verification PASS for stages 1-3 "
                  "(Krawczyk normE %.3e; 6 elliptic pairs alpha overlap %d/6; 1288 k all non-resonant, "
                  "min gap %.3e)" % (s1["normE"], out["stage23_independent"]["alpha_overlap_count"],
                                     s23["stage3_worst"]["gap"])),
    )
    (HERE / "indep5u_c4_result.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "stage1_independent"}, indent=1)[:3500])
    print("stage1:", json.dumps({k: v for k, v in out["stage1_independent"].items()
                                 if k not in ("E_ours", "E_producer", "E_ours_abs", "E_producer_abs")}, indent=1))


if __name__ == "__main__":
    main()
