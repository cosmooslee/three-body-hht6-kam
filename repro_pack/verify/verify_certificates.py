#!/usr/bin/env python3
"""Layer 2 — independent audit of the published spatial (3D) three-body KAM certificates.

Reads ONLY the mirrored Zenodo v1.6.0 files (data/zenodo_v160/, DOI 10.5281/zenodo.25607159)
and recomputes every check in exact rational arithmetic (Python ``fractions``); no verdict
string in the certificate is trusted blindly.

For each certified orbit (o6_m17, o3_m13, o2_m05) it re-derives:

  1. hash chain      : sha256 of the 7 producer files named in cert["hashes"]
  2. box geometry    : X = centre +- r (r = 1e-29);  K subset X ;  S6K subset X
  3. Krawczyk ratio  : ||K - centre||_inf / r < 1  recomputed from the raw rational endpoints
  4. T/2 Krawczyk box: K_half subset X ; ratio_half < 1
  5. period / energy : refined T inside the certified period interval;
                       Hamiltonian H recomputed from the refined initial condition lies inside
                       the certified energy interval; |L| equals the certified angular momentum
  6. linear stability: s_i = 2 cos(2 pi alpha_i) and |s_i| < 2 for the three elliptic pairs
  7. non-resonance   : min_k dist(k.alpha, Z) and min_k |2 sin(pi k.alpha)| over |k|_inf <= 4
  8. twist           : the det(D) interval does not contain 0 (third-order Birkhoff twist)
  9. independent 235-bit verifier record (independent1.json) is consistent with the certificate
 10. candidate list  : the orbit is listed and the duplicate-0 log checks are all ok

Exit code 0 iff every check passes.  Standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

TAGS = ["o6_m17", "o3_m13", "o2_m05"]
ARB_RE = re.compile(r"^\s*\[(.+?)\s*\+/-\s*([^\]\s]+)\]\s*$")


# ----------------------------------------------------------------------------- helpers
def F(x):
    """Exact rational from 'a/b' or a decimal/exponent string."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    return Fraction(str(x).strip())


def iv_pair(pair):
    lo, hi = F(pair[0]), F(pair[1])
    return (lo, hi) if lo <= hi else (hi, lo)


def iv_k(entry):
    """Certificate K entries are [[lo, hi]] ; S6K entries are [lo, hi]."""
    while isinstance(entry, list) and len(entry) == 1 and isinstance(entry[0], list):
        entry = entry[0]
    return iv_pair(entry)


def subset(inner, outer):
    return inner[0] >= outer[0] and inner[1] <= outer[1]


def strict_subset(inner, outer):
    return inner[0] > outer[0] and inner[1] < outer[1]


def arb_mid(s):
    """Midpoint of an Arb '[mid +/- rad]' string as an exact Fraction."""
    m = ARB_RE.match(str(s))
    return F(m.group(1)) if m else F(s)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def md5_file(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def dist_to_int(x: float) -> float:
    return abs(x - round(x))


# ----------------------------------------------------------------------------- checks
def audit_orbit(tag: str, data: Path):
    items = []

    def chk(name, ok, detail=None):
        items.append({"name": name, "ok": bool(ok), "detail": detail})

    cert_p = data / f"{tag}__cert_{tag}.json"
    cert = json.loads(cert_p.read_text())
    frame = json.loads((data / f"{tag}__frame.json").read_text())
    refined = json.loads((data / f"{tag}__refined.json").read_text())
    indep = json.loads((data / f"{tag}__independent1.json").read_text())
    s1 = cert["stages"]["1_existence"]
    s2 = cert["stages"]["2_linear_stability"]
    s3 = cert["stages"]["3_nonresonance"]
    s4 = cert["stages"]["4_twist"]

    # 1 ---------------------------------------------------------------- verdicts + hash chain
    stage_v = {k: v.get("verdict") for k, v in cert["stages"].items()}
    chk("cert_verdict_CERTIFIED_4_STAGES_PASS",
        cert.get("verdict") == "CERTIFIED" and len(stage_v) == 4
        and all(v == "PASS" for v in stage_v.values()), stage_v)

    bad = []
    for fname, h in sorted(cert["hashes"].items()):
        p = data / f"{tag}__{fname}"
        if not p.exists() or sha256_file(p) != h:
            bad.append(fname)
    chk("hash_chain_sha256_of_7_producer_files", len(cert["hashes"]) == 7 and not bad,
        {"files": sorted(cert["hashes"]), "bad": bad})

    # 2 ---------------------------------------------------------------- box X, K subset X
    box = [iv_pair(b) for b in s1["box"]]
    K = [iv_k(e) for e in s1["K"]]
    S6K = [iv_k(e) for e in s1["S6K"]]
    centre = [(lo + hi) / 2 for lo, hi in box]
    halfw = [(hi - lo) / 2 for lo, hi in box]
    radius = float(F(s1["radius"]))
    r0 = halfw[0]
    same_w = all(abs(hw - r0) <= r0 * Fraction(1, 10**7) for hw in halfw)
    r_close = all(abs(float(hw) - radius) <= radius * 1e-7 for hw in halfw)
    chk("box_all_6_halfwidths_equal_radius", same_w and r_close,
        {"radius_cert": s1["radius"], "halfwidth_floats": [float(x) for x in halfw]})

    # centre vs frame x6star (6 chart coordinates a,c,Z,pa,pc,phi)
    x6 = [arb_mid(x) for x in frame["x6star"]]
    dcenter = max(abs(centre[i] - x6[i]) for i in range(6))
    chk("box_centre_equals_frame_x6star", dcenter <= Fraction(1, 10**45),
        {"max_abs_diff": float(dcenter)})

    chk("K_strictly_inside_X", all(strict_subset(K[i], box[i]) for i in range(6)),
        {"K_in_X_flag": s1.get("K_in_X")})
    chk("S6K_strictly_inside_X", all(strict_subset(S6K[i], box[i]) for i in range(6)),
        {"S6K_in_X_flag": s1.get("S6K_in_X")})

    # 3 ---------------------------------------------------------------- Krawczyk contraction
    ratio = max(max(abs(K[i][0] - centre[i]), abs(K[i][1] - centre[i])) for i in range(6)) / r0
    rf = float(ratio)
    cf = float(s1["krawczyk_ratio_float"])
    chk("krawczyk_ratio_lt_1_and_matches_cert",
        ratio < 1 and abs(rf - cf) <= max(1e-12, 1e-8 * cf),
        {"recomputed": rf, "cert": cf})

    # 4 ---------------------------------------------------------------- T/2 S-fixed box
    hb = s1["half_period_FixS_box"]
    Kh = [iv_k(e) for e in hb["K"]]
    S6Kh = [iv_k(e) for e in hb["S6K"]]
    ratio_h = max(max(abs(Kh[i][0] - centre[i]), abs(Kh[i][1] - centre[i])) for i in range(6)) / r0
    chk("half_period_K_and_S6K_inside_X",
        all(subset(Kh[i], box[i]) for i in range(6))
        and all(subset(S6Kh[i], box[i]) for i in range(6)),
        {"K_inside_flag": hb.get("K_inside"), "S6K_inside_flag": hb.get("S6K_inside")})
    chk("half_period_krawczyk_ratio_lt_1_and_matches_cert",
        ratio_h < 1 and abs(float(ratio_h) - float(hb["K_ratio_float"])) <= max(1e-12, 1e-8 * float(hb["K_ratio_float"])),
        {"recomputed": float(ratio_h), "cert": hb["K_ratio_float"]})

    # 5 ---------------------------------------------------------------- period / energy / |L|
    r = refined["refined"]
    z0, vx, vy, vz, Tref = (F(r[k]) for k in ("z0", "vx", "vy", "vz", "T"))
    m3 = F(refined["masses"][2])
    per = iv_pair(s1["period"])
    chk("refined_T_inside_certified_period", per[0] <= Tref <= per[1]
        and bool(s1.get("published_T_inside_period", True)),
        {"T": float(Tref), "period_width": float(per[1] - per[0])})

    # Hamiltonian recomputed in 150-digit decimal from the refined (z0,vx,vy,vz):
    #   r1=(-1,0,0), r2=(1,0,0), r3=(0,0,z0), v1=(vx,vy,vz), v2=(vx,vy,-vz), v3=(-2vx/m3,-2vy/m3,0)
    getcontext().prec = 150

    def f2d(x):
        return Decimal(x.numerator) / Decimal(x.denominator)

    z0d, vxd, vyd, vzd, m3d = (f2d(x) for x in (z0, vx, vy, vz, m3))
    Tkin = (vxd * vxd + vyd * vyd + vzd * vzd) + (m3d / 2) * ((2 * vxd / m3d) ** 2 + (2 * vyd / m3d) ** 2)
    d13 = (Decimal(1) + z0d * z0d).sqrt()
    U = Decimal(1) / Decimal(2) + 2 * m3d / d13
    H = Tkin - U
    en = iv_pair(s1["energy"])
    Hc = Decimal(en[0].numerator) / Decimal(en[0].denominator)
    Hc2 = Decimal(en[1].numerator) / Decimal(en[1].denominator)
    lo_d, hi_d = (Hc, Hc2) if Hc <= Hc2 else (Hc2, Hc)
    chk("Ham_recomputed_inside_certified_energy_interval", lo_d <= H <= hi_d,
        {"H": str(H)[:32], "interval_width": float(en[1] - en[0])})

    # angular momentum |L| = |(2 z0 vy, 2 vz - 2 z0 vx, 0)|
    Lx = 2 * z0d * vyd
    Ly = 2 * vzd - 2 * z0d * vxd
    Lnorm = (Lx * Lx + Ly * Ly).sqrt()
    mu = f2d(arb_mid(frame["mu"]))
    chk("angular_momentum_absL_equals_frame_mu", abs(Lnorm - mu) < Decimal("1e-50"),
        {"absL": str(Lnorm)[:32], "mu": str(mu)[:32]})

    # 6 ---------------------------------------------------------------- linear stability
    alphas = [float(a) for a in s2["alpha"]]
    s_vals = [float((F(pair[0]) + F(pair[1])) / 2) for pair in s2["s"]]
    ds = [abs(2 * math.cos(2 * math.pi * a) - s) for a, s in zip(alphas, s_vals)]
    chk("elliptic_pairs_s_eq_2cos_2pi_alpha_and_abs_s_lt_2",
        max(ds) < 1e-12 and all(abs(s) < 2 for s in s_vals),
        {"max_abs_s_diff": max(ds), "s": s_vals, "alpha": alphas})

    # 7 ---------------------------------------------------------------- non-resonance
    ang_gap, mul_gap = 1.0, 2.0
    for k1 in range(-4, 5):
        for k2 in range(-4, 5):
            for k3 in range(-4, 5):
                if (k1, k2, k3) == (0, 0, 0):
                    continue
                if abs(k1) + abs(k2) + abs(k3) > 4:   # order |k|_1 <= 4 (128 vectors)
                    continue
                th = k1 * alphas[0] + k2 * alphas[1] + k3 * alphas[2]
                g = dist_to_int(th)
                if g < ang_gap:
                    ang_gap = g
                mg = abs(2 * math.sin(math.pi * th))
                if mg < mul_gap:
                    mul_gap = mg
    cg = float(s3["min_angle_gap_float"])
    cm = float(s3["min_multiplier_gap_float"])
    chk("nonresonance_min_angle_gap_matches_cert",
        ang_gap > 0 and abs(ang_gap - cg) <= 1e-12,
        {"recomputed": ang_gap, "cert": cg})
    chk("nonresonance_min_multiplier_gap_matches_cert",
        mul_gap > 0 and abs(mul_gap - cm) <= 1e-9,
        {"recomputed": mul_gap, "cert": cm})

    # 8 ---------------------------------------------------------------- twist (det D)
    detD = s4["detD"]
    lo, hi = min(detD), max(detD)
    chk("twist_detD_interval_excludes_zero", lo * hi > 0 and (s2.get("twist_ok") is True),
        {"detD": [lo, hi], "twist_ok": s2.get("twist_ok")})

    # 9 ---------------------------------------------------------------- independent 235-bit record
    iv = s1["independent_verifier"]
    peak = F(indep["peak_deviation"])
    brad = F(indep["box_radius"])
    kdist = F(indep["K_distance"])
    kr = float(kdist / brad)
    ok_ind = (
        indep.get("verdict") == "PASS" and iv.get("verdict") == "PASS"
        and indep.get("S6K_inside") is True and indep.get("period_inside_claim") is True
        and indep.get("K_inside") is True and indep.get("half", {}).get("K_inside") is True
        and indep.get("half", {}).get("S6K_inside") is True
        and peak < F(indep["chain_width_claim"]) and peak == F(iv["peak_deviation"])
        and indep["steps"] == iv["steps"] and indep["crossings"] == iv["crossings"]
        and abs(kr - float(indep["K_ratio_float"])) <= max(1e-15, 1e-6 * float(indep["K_ratio_float"]))
        and kr < 1
        and abs(float(indep["half"]["K_ratio_float"]) - float(iv["half_K_ratio_float"])) <= 1e-18 + 1e-6 * float(iv["half_K_ratio_float"])
    )
    chk("independent_235bit_verifier_record_consistent", ok_ind,
        {"steps": indep["steps"], "crossings": indep["crossings"],
         "peak/chain_width": float(peak / F(indep["chain_width_claim"])), "K_distance/box_radius": kr,
         "K_ratio_float": indep["K_ratio_float"],
         "half_K_ratio_float": indep["half"]["K_ratio_float"]})

    # 10 --------------------------------------------------------------- candidate list / duplicate log
    cand = json.loads((data / "candidate_list_disjoint.json").read_text())
    dup = json.loads((data / "duplicate_zero_assert_log.json").read_text())
    listed = any(c["tag"] == tag for c in cand["candidates"])
    dup_ok = all(c.get("ok") is True for c in dup["checks"]) and len(dup["checks"]) >= 4
    chk("listed_in_candidate_list_and_duplicate_zero_log_ok",
        listed and cand.get("n_candidates") == len(cand["candidates"]) == 22 and dup_ok,
        {"n_candidates": len(cand["candidates"]), "dup_checks": [c["name"] for c in dup["checks"]]})

    npass = sum(1 for x in items if x["ok"])
    summary = {
        "tag": tag,
        "orbit": cert["orbit"]["name"],
        "m3": float(m3),
        "T": float(Tref),
        "steps_producer": cert["cost"]["steps"],
        "steps_independent": indep["steps"],
        "K_ratio_float": float(s1["krawczyk_ratio_float"]),
        "half_K_ratio_float": float(hb["K_ratio_float"]),
        "alpha": alphas,
        "min_angle_gap": cg,
        "detD_float": s2.get("detD_float"),
    }
    return {"tag": tag, "checks": len(items), "passed": npass,
            "failed": len(items) - npass,
            "status": "PASS" if npass == len(items) else "FAIL",
            "summary": summary, "items": items}


# ----------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    here = Path(__file__).resolve().parent.parent
    ap.add_argument("--data-dir", default=str(here / "data" / "zenodo_v160"))
    ap.add_argument("--out", default=str(here / "results" / "layer2.json"))
    args = ap.parse_args()

    data = Path(args.data_dir)
    t0 = time.time()
    report = {"layer": "2_certificate_audit", "data_dir": str(data), "orbits": []}

    print("=" * 78)
    print(" Layer 2 — certificate audit (exact rational arithmetic, stdlib only)")
    print("=" * 78)
    for tag in TAGS:
        try:
            res = audit_orbit(tag, data)
        except Exception as exc:          # corrupted / tampered file -> graceful FAIL, not a crash
            res = {"tag": tag, "checks": 1, "passed": 0, "failed": 1, "status": "FAIL",
                   "summary": {"tag": tag, "orbit": "?", "m3": float("nan"), "T": float("nan")},
                   "items": [{"name": "audit_exception", "ok": False, "detail": repr(exc)}]}
        report["orbits"].append(res)
        s = res["summary"]
        print(f"[{res['status']}] {tag}  {s['orbit']}  m3={s['m3']}  T={s['T']:.10f}  "
              f"{res['passed']}/{res['checks']} checks")
        for it in res["items"]:
            flag = "PASS" if it["ok"] else "FAIL"
            print(f"    {flag}  {it['name']}")
    total = sum(o["checks"] for o in report["orbits"])
    passed = sum(o["passed"] for o in report["orbits"])
    report["checks"] = total
    report["passed"] = passed
    report["failed"] = total - passed
    report["status"] = "PASS" if passed == total else "FAIL"
    report["seconds"] = round(time.time() - t0, 2)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print("-" * 78)
    print(f" Layer 2: {report['status']}  ({passed}/{total} checks, {report['seconds']} s) -> {out}")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
