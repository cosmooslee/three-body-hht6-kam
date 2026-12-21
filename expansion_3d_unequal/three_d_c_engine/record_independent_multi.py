#!/usr/bin/env python3
"""Record the independent stage-1 verification (indep_3d_multi.py,
orbits/<tag>/independent1.json) in the certificates of the multi-orbit 3D runs.

For each tag: adds stages.1_existence.independent_verifier (mirroring the
unequal_2021 certificate field), appends one sentence to 'note', and adds the
sha256 of independent1.json / plan_indep.json to 'hashes'.  No verification
arithmetic is touched here; only bookkeeping.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def record(tag):
    d = HERE / "orbits" / tag
    cert_p = d / f"cert_{tag}.json"
    cert = json.loads(cert_p.read_text())
    ind = json.loads((d / "independent1.json").read_text())
    assert ind.get("verdict") == "PASS"
    cert["stages"]["1_existence"]["independent_verifier"] = dict(
        driver=ind.get("driver"),
        verdict="PASS",
        arithmetic=ind.get("arithmetic"),
        steps=ind.get("steps"),
        crossings=ind.get("crossings"),
        bits=ind.get("bits"),
        order=ind.get("order"),
        masses=ind.get("masses"),
        contraction=ind.get("defect_norm_float"),
        peak_deviation=ind.get("peak_deviation"),
        K_distance=ind.get("K_distance"),
        chain_tolerance=ind.get("chain_tolerance"),
        chain_width_claim=ind.get("chain_width_claim"),
        box_radius=ind.get("box_radius"),
        K_ratio_float=ind.get("K_ratio_float"),
        half_K_ratio_float=ind["half"]["K_ratio_float"],
        S6K_inside=ind.get("S6K_inside"),
        period=ind.get("period"),
        period_inside_claim=ind.get("period_inside_claim"),
        shift_final_n=ind.get("shift_final_n"),
        shift_half_n=ind.get("shift_half_n"),
        plan_file=ind.get("plan_file"),
        jet_file=ind.get("jet_file"),
        seconds_prove=ind.get("seconds_prove"),
        seconds_total_last_run=ind.get("seconds_total"),
        verifier_version=ind.get("verifier_version"),
    )
    add = (" Stage 1 is checked twice: by the producer Krawczyk here and by the independent "
           "235-bit fixed-point verifier three-body-kam/expansion_3d_unequal/three_d_c_engine/"
           "indep_3d_multi.py (see stages.1_existence.independent_verifier; independent1.json).")
    if "indep_3d_multi.py" not in cert.get("note", ""):
        cert["note"] = cert.get("note", "") + add
    hs = cert.setdefault("hashes", {})
    for name in ("independent1.json", "plan_indep.json"):
        p = d / name
        if p.exists():
            hs[name] = hashlib.sha256(p.read_bytes()).hexdigest()
    cert_p.write_text(json.dumps(cert, indent=1))
    print(f"[{tag}] recorded independent_verifier: steps={ind['steps']} "
          f"K/r={ind['K_ratio_float']:.3g} peak={ind['peak_deviation_float']:.3g} "
          f"verdict={cert['verdict']}")


if __name__ == "__main__":
    for t in ("o2_m06", "o2_m14", "o2_m16"):
        record(t)
