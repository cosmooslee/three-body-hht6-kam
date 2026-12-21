#!/usr/bin/env python3
"""
verify_tables.py -- independent consistency check of

  (1) the archived source certificate / independent-verifier / plan / refined JSON
      of the nine spatial three-body orbits (three_d_pilot and three_d_c_engine),
  (2) every generated LaTeX table fragment (tables/*.tex) and every numeric macro
      (tables/macros.tex) against that JSON,
  (3) the compiled main.pdf (page count, table captions, abstract word count,
      every numeric table cell found in the extracted PDF text, no ``??`` and no
      compile warnings/overfull boxes in main.log).

Writes data/verification_report.json and data/verification_report.txt.
Exit status 0 iff every check passes.

Reads (does not modify) the same read-only inputs as scripts/build_tables.py.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from collections import Counter
from fractions import Fraction
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parent
EXP = ROOT / "expansion_3d_unequal"
ENG = EXP / "three_d_c_engine"
PILOT = EXP / "three_d_pilot"
ORBITS = ENG / "orbits"
CATALOG = EXP / "data" / "initial-condition-of-3D-periodic-orbits.txt"
TABLES = PKG / "tables"
PDF = PKG / "main.pdf"
LOG = PKG / "main.log"

FAILS: list[str] = []
CHECKS = {"n": 0}


def check(cond: bool, msg: str):
    CHECKS["n"] += 1
    if not cond:
        FAILS.append(msg)


def fnum(s):
    if isinstance(s, (int, float)):
        return float(s)
    s = str(s).strip()
    return float(Fraction(s)) if ("/" in s and " " not in s) else float(s)


def arb_mid(s):
    if isinstance(s, (int, float)):
        return float(s)
    t = str(s).strip()
    if t.startswith("["):
        t = t[1:-1]
        t = t.split("+/-")[0].split("±")[0].strip()
        if "," in t and "/" in t:
            a, b = t.split(",")
            return 0.5 * (mid_of(a.strip()) + mid_of(b.strip()))
        t = t.split(",")[0].strip()
    return fnum(t)


def mid_of(v):
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return 0.5 * (mid_of(v[0]) + mid_of(v[1]))
    return arb_mid(v)


def hi_of(v):
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return hi_of(v[1])
    return mid_of(v)


def lo_of(v):
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return lo_of(v[0])
    return mid_of(v)


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# 1. load sources
# ---------------------------------------------------------------------------

def cert_paths(reg):
    out = {}
    for tag, meta in reg.items():
        if tag == "o9":
            out[tag] = dict(cert=PILOT / "o9_certified_certificate.json",
                            plan=PILOT / "plan8d.json",
                            refined=PILOT / "o9_refined.json",
                            frame=PILOT / "frame8d.json",
                            birk=PILOT / "birkhoff8d_results.json",
                            ind=PILOT / "indep_o9_results.json",
                            dir=PILOT, pilot=True)
        else:
            d = ORBITS / tag
            out[tag] = dict(cert=d / f"cert_{tag}.json",
                            plan=d / "plan8d.json",
                            refined=d / "refined.json",
                            frame=d / "frame.json",
                            birk=d / "birkhoff8d_results.json",
                            ind=d / "independent1.json",
                            dir=d, pilot=False)
    return out


def load_all():
    reg = json.loads((ORBITS / "registry.json").read_text())
    cp = cert_paths(reg)
    certs = {}
    for tag, meta in reg.items():
        p = cp[tag]
        if not p["cert"].exists():
            continue
        cert = json.loads(p["cert"].read_text())
        plan = json.loads(p["plan"].read_text())
        refined = json.loads(p["refined"].read_text())
        frame = json.loads(p["frame"].read_text())
        birk = json.loads(p["birk"].read_text())
        ind = json.loads(p["ind"].read_text())
        certs[tag] = dict(meta=meta, paths=p, cert=cert, plan=plan,
                          refined=refined, frame=frame, birk=birk, ind=ind)
    cands = json.loads((ENG / "candidates.json").read_text())
    cand_map = {(int(c["idx"]), round(float(c["m3"]), 6)): c for c in cands}
    pending = []
    for t, meta in reg.items():
        if t in certs:
            continue
        key = (int(meta["idx"]), round(float(meta["m3"]), 6))
        c = cand_map.get(key)
        # pending = an uncertified screened candidate that passed both thresholds;
        # a candidate below a threshold is an excluded ("out") row, not pending.
        if c is not None and float(c["gap"]) >= 0.004 and float(c["rmin"]) > 0.045:
            pending.append(t)
    registered_uncertified = sorted(t for t in reg if t not in certs)
    half = json.loads((ENG / "half_hits.json").read_text())
    scr = json.loads((ENG / "screen15.json").read_text())
    bench4 = json.loads((ENG / "bench_4steps_py.json").read_text())
    bench10 = json.loads((ENG / "bench_10steps_fast.json").read_text())
    x8 = json.loads((PILOT / "xcheck8d_results.json").read_text())
    xh = json.loads((PILOT / "xcheck_hp_results.json").read_text())
    flo = json.loads((PILOT / "floquet6d_results.json").read_text())
    ext_probe = json.loads((ENG / "screen_ext_probe_15_40.json").read_text())
    ext_rows = json.loads((ENG / "screen_ext_candidates.json").read_text())
    attic_cert = ORBITS / "o4_m20" / "attic_tol1e-30" / "cert_o4_m20_FAILED_twist.json"
    attic_plan = ORBITS / "o4_m20" / "attic_tol1e-30" / "plan.json"
    attic = None
    if attic_cert.exists():
        attic = dict(cert=json.loads(attic_cert.read_text()),
                     plan=json.loads(attic_plan.read_text()))
    return dict(reg=reg, cp=cp, certs=certs, pending=pending, cands=cands,
                registered_uncertified=registered_uncertified,
                ext_probe=ext_probe, ext_rows=ext_rows,
                half=half, scr=scr, bench4=bench4, bench10=bench10,
                x8=x8, xh=xh, flo=flo, attic=attic)


# ---------------------------------------------------------------------------
# 2. source self-consistency
# ---------------------------------------------------------------------------

def check_sources(S):
    reg, certs, pending = S["reg"], S["certs"], S["pending"]
    check(len(certs) == 10, f"expected 10 certified orbits, got {len(certs)}")
    check(len(pending) == 0, f"expected no pending candidate, got {pending}")
    check(S["registered_uncertified"] == ["o13_m09", "o6_m17"],
          f"unexpected uncertified registry tags {S['registered_uncertified']}")
    for tag in ("o1_m15", "o7_m19", "o21_m07", "o36_m09"):
        check(tag in certs, f"new orbit {tag} certificate missing")

    for tag, d in certs.items():
        c, meta = d["cert"], d["meta"]
        st = c["stages"]
        e, l, n, t = (st["1_existence"], st["2_linear_stability"],
                      st["3_nonresonance"], st["4_twist"])
        check(c["verdict"] == "CERTIFIED", f"{tag}: verdict {c['verdict']}")
        for k in ("1_existence", "2_linear_stability", "3_nonresonance", "4_twist"):
            check(st[k]["verdict"] == "PASS", f"{tag}: stage {k} verdict {st[k]['verdict']}")
        check(c["stage_verdicts"] == {k: "PASS" for k in
                                      ("1_existence", "2_linear_stability",
                                       "3_nonresonance", "4_twist")},
              f"{tag}: stage_verdicts block")
        # identity
        masses = c["orbit"]["masses"]
        check(float(masses[2]) == float(meta["m3"]) and float(masses[0]) == 1.0
              and float(masses[1]) == 1.0, f"{tag}: masses {masses} vs registry {meta['m3']}")
        if "idx" in d["frame"]:
            check(int(d["frame"]["idx"]) == int(meta["idx"]), f"{tag}: frame idx")
        m = re.match(r"O_?(\d+)\(([0-9.]+)\)", c["orbit"]["name"])
        check(m is not None and int(m.group(1)) == int(meta["idx"])
              and abs(float(m.group(2)) - float(meta["m3"])) < 1e-12,
              f"{tag}: certificate orbit name {c['orbit']['name']}")
        # stage 1
        check(e["K_in_X"] is True and e["S6K_in_X"] is True, f"{tag}: K/S6K in X")
        check(e["krawczyk_ratio_float"] < 1.0, f"{tag}: K/r {e['krawczyk_ratio_float']}")
        check(0 < e["half_period_FixS_box"]["K_ratio_float"] < 1.0,
              f"{tag}: half K/r")
        check(e["half_period_FixS_box"].get("verdict") == "PASS", f"{tag}: half box verdict")
        check(e["half_period_FixS_box"].get("K_inside") is True
              and e["half_period_FixS_box"].get("S6K_inside") is True,
              f"{tag}: half box inclusions")
        check(abs(fnum(e["defect_norm_upper"]) - e["defect_norm_float"])
              <= 1e-12 * max(1.0, abs(e["defect_norm_float"])),
              f"{tag}: defect_norm rational vs float")
        check(Fraction(e["period"][0]) < Fraction(e["period"][1]), f"{tag}: period order")
        Tref = Fraction(str(d["refined"]["refined"]["T"]))
        check(Fraction(e["period"][0]) <= Tref <= Fraction(e["period"][1]),
              f"{tag}: refined T not inside certified period")
        check(e.get("published_T_inside_period") is True, f"{tag}: published_T_inside_period flag")
        if e.get("T_minus_published") is not None:
            mid = float((Fraction(e["period"][0]) + Fraction(e["period"][1])) / 2)
            check(abs((mid - float(Tref)) - e["T_minus_published"])
                  <= 1e-25 * max(1.0, abs(mid)), f"{tag}: T_minus_published consistency")
        check(e["max_chain_link"] is not None and hi_of(e["max_chain_link"]) < 1e-20,
              f"{tag}: max_chain_link bound")
        tol = float(d["plan"]["tol"])
        check(hi_of(e["time_tail_max"]) <= tol * 1.0000001 + 1e-300,
              f"{tag}: time tail {hi_of(e['time_tail_max'])} > tol {tol}")
        check(e["crossings"] == e["interior_crossings"] + 1, f"{tag}: crossings/interior")
        check(len(d["plan"]["steps"]) == e["contour_steps"], f"{tag}: plan step count")
        check(d["plan"]["N"] == e["time_terms"] and d["plan"]["bits"] == e["precision_bits"],
              f"{tag}: plan N/bits")
        # jet radii positive and ordered
        jr = [hi_of(x) for x in e["jet_radii"]]
        check(all(x > 0 for x in jr) and jr[0] < jr[1] < jr[2], f"{tag}: jet radii order")
        # stage 2
        ss = [mid_of(x) for x in l["s"]]
        ss_sorted = sorted(ss)
        check(all(-2 < x < 2 for x in ss), f"{tag}: s not in (-2,2)")
        for i in range(1, 3):
            check(hi_of(l["s"][i - 1]) < lo_of(l["s"][i]) or ss_sorted[i - 1] < ss_sorted[i],
                  f"{tag}: s unordered")
        check(len(set(l["krein_signs"])) >= 1 and all(x in (-1, 1) for x in l["krein_signs"]),
              f"{tag}: krein signs")
        # alpha = acos(s/2)/(2 pi), pairwise
        alpha_st = [mid_of(x) for x in l["alpha"]]
        for x, a in zip(ss, alpha_st):
            check(abs(a - math.acos(x / 2) / (2 * math.pi)) < 1e-12,
                  f"{tag}: alpha not acos(s/2)/2pi for s={x}")
        # det D consistent between stage 2 and stage 4
        check(abs(mid_of(l["detD"]) - mid_of(t["detD"])) < 1e-9 * max(1.0, abs(mid_of(t["detD"]))),
              f"{tag}: detD stage2/stage4 mismatch")
        check(l["twist_ok"] is True and t["twist_ok"] is True, f"{tag}: twist_ok")
        # stage 3
        mg, ag, qd = n["min_multiplier_gap_float"], n["min_angle_gap_float"], mid_of(n["quadratic_divisor_min"])
        check(mg > 0 and ag > 0 and qd > 0, f"{tag}: non-positive gap")
        check(abs(mg - 2 * abs(math.sin(math.pi * ag))) < 1e-6 * max(1.0, mg),
              f"{tag}: min multiplier gap != 2|sin(pi*angle)| ({mg} vs {ag})")
        # stage 4
        dlo, dhi = t["detD"]
        check(dlo < dhi and not (dlo <= 0 <= dhi), f"{tag}: detD interval contains zero")
        check(abs((dhi - dlo) - t["detD_width"]) < 1e-9 * max(1.0, abs(dhi)),
              f"{tag}: detD width mismatch")
        for g in t.get("symmetry_gap") or []:
            check(lo_of(g) <= 0 <= hi_of(g), f"{tag}: symmetry gap excludes 0")
        check(mid_of(t["uniform_cubic_radius"]) > 0, f"{tag}: uniform cubic radius")
        # refined data
        rf = d["refined"]["refined"]
        for key in ("z0", "vx", "vy", "vz", "T"):
            check(bool(rf.get(key)), f"{tag}: refined missing {key}")
        check(len(str(rf["z0"]).replace("-", "").replace(".", "")) >= 60,
              f"{tag}: refined z0 digits")
        # plan
        check(str(d["plan"]["width"]) == "1e-80", f"{tag}: plan width")
        # independent verifier
        ind = d["ind"]
        if d["paths"]["pilot"]:
            ok = bool(ind["K_inside"] and ind["S6K_inside"] and ind["half"].get("ok")
                      and ind["period_inside_claim"] and ind["K_ratio_float"] < 1
                      and ind["half"]["K_ratio_float"] < 1)
            check(ok, f"{tag}: pilot independent verifier not PASS")
            check(ind["expected_crossings"] == e["crossings"] == ind["crossings"],
                  f"{tag}: pilot independent crossings")
            check(ind["steps"] == e["contour_steps"], f"{tag}: pilot independent steps")
        else:
            check(ind["verdict"] == "PASS", f"{tag}: independent verdict {ind['verdict']}")
            check(ind["expected_crossings"] == e["crossings"] == ind["crossings"],
                  f"{tag}: independent crossings")
            check(ind["K_inside"] is True and ind["S6K_inside"] is True, f"{tag}: indep K/S6K")
            check(ind["period_inside_claim"] is True, f"{tag}: indep period claim")
            check(ind["K_ratio_float"] < 1 and ind["half"]["K_ratio_float"] < 1,
                  f"{tag}: indep K/r")
            check(ind["bits"] == 235 and ind["order"] == 56, f"{tag}: indep bits/order")
            iv = e.get("independent_verifier")
            check(iv is not None, f"{tag}: certificate missing independent_verifier block")
            if iv:
                for k in ("verdict", "bits", "order", "steps", "crossings",
                          "contraction", "K_ratio_float",
                          "S6K_inside", "shift_final_n", "shift_half_n"):
                    check(iv.get(k) == ind.get(k), f"{tag}: embedded indep {k} mismatch")
                check(iv.get("half_K_ratio_float") == ind["half"]["K_ratio_float"],
                      f"{tag}: embedded indep half_K_ratio_float mismatch")
                check(abs(fnum(iv["peak_deviation"]) - ind["peak_deviation_float"])
                      <= 1e-12 * max(1.0, ind["peak_deviation_float"]),
                      f"{tag}: embedded peak deviation")
        # hashes
        for name, h in c.get("hashes", {}).items():
            fp = d["paths"]["dir"] / name
            check(fp.exists(), f"{tag}: hashed file missing {name}")
            if fp.exists():
                check(sha256(fp) == h, f"{tag}: sha256 mismatch for {name}")
        # certificate body fields consistent with refined frame
        check(d["frame"]["x6star"][0].startswith("2.000"), f"{tag}: x6star a=2")
        check(abs(arb_mid(d["frame"]["x6star"][1]) - abs(float(rf["z0"]))) < 1e-40,
              f"{tag}: x6star c != |z0|")

    # O4 attic certificate (failed run) is archived and consistent
    at = S["attic"]
    check(at is not None, "O4 attic certificate missing")
    if at is not None:
        fa, pa = at["cert"], at["plan"]
        check(fa["verdict"] == "FAILED", f"attic verdict {fa['verdict']}")
        check(fa["stage_verdicts"]["4_twist"] == "FAIL", "attic stage4 not FAIL")
        check(fa["stage_verdicts"]["1_existence"] == "PASS", "attic stage1 not PASS")
        check(fa["stages"]["4_twist"]["detD"][0] <= 0 <= fa["stages"]["4_twist"]["detD"][1],
              "attic detD does not contain zero")
        check(str(pa["tol"]) == "1e-30" and str(certs["o4_m20"]["plan"]["tol"]) == "1e-34",
              "attic/final tol values")
        check(len(pa["steps"]) == fa["stages"]["1_existence"]["contour_steps"],
              "attic plan step count")

    # catalogue and screening
    rows = []
    for ln in CATALOG.read_text().splitlines():
        m = re.match(r"^O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])",
                     ln.strip())
        if m:
            rows.append(m.groups())
    cat_stable = sum(1 for r in rows if r[7] == "S")
    check(len(rows) == 10059, f"catalogue rows {len(rows)}")
    check(cat_stable == 1996 and len(rows) - cat_stable == 8063,
          f"catalogue S/U {cat_stable}/{len(rows)-cat_stable}")
    short = [r for r in rows if r[7] == "S" and float(r[6]) < 15.0]
    check(len(short) == 40, f"catalogue stable T<15 {len(short)}")
    check(len(S["scr"]) == len(short), "screen15 rows != 40")
    check(len(S["half"]) == 15, f"half hits {len(S['half'])}")
    check(len(S["cands"]) == 15, f"candidates {len(S['cands'])}")
    hs = {(int(h["idx"]), round(float(h["m3"]), 6)) for h in S["half"]}
    cs = {(int(c["idx"]), round(float(c["m3"]), 6)) for c in S["cands"]}
    check(hs == cs, "half_hits and candidates sets differ")
    cert_keys = {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6)) for d in certs.values()}
    pend_keys = {(int(reg[t]["idx"]), round(float(reg[t]["m3"]), 6)) for t in pending}
    for c in S["cands"]:
        key = (int(c["idx"]), round(float(c["m3"]), 6))
        if key in cert_keys:
            check(key not in pend_keys, f"candidate {key} both certified and pending")
        elif key in pend_keys:
            check(key not in cert_keys, f"candidate {key} pending")
        else:
            check(not (float(c["gap"]) >= 0.004 and float(c["rmin"]) > 0.045),
                  f"excluded candidate {key} passes both screening thresholds")
    for c in S["cands"]:
        key = (int(c["idx"]), round(float(c["m3"]), 6))
        if key in cert_keys or key in pend_keys:
            if key == (7, 1.9):
                # O7(1.9) was re-selected from below the r_min filter and certified
                check(float(c["gap"]) >= 0.004 and float(c["rmin"]) <= 0.045,
                      "O7(1.9) re-selected candidate is not just below the r_min filter")
            else:
                check(float(c["gap"]) >= 0.004 and float(c["rmin"]) > 0.045,
                      f"certified/pending candidate {key} fails a screening threshold")
    check(len(S["cands"]) == 15 and all(float(c["cmin"]) < 1 for c in S["cands"]),
          "all candidates must have cap < 1")
    # every candidate invariant
    for c in S["cands"]:
        check(float(c["bdot"]) > 0, f"candidate bdot<=0 {c['idx']}")
        check(0 < float(c["cmin"]) < 1, f"candidate cap out of (0,1) {c['idx']}")
        check(float(c["gap"]) > 0 and float(c["rmin"]) > 0, f"candidate gap/rmin {c['idx']}")
    # benchmark step files
    check(len(S["bench4"]["steps"]) == 4 and len(S["bench10"]["steps"]) == 10,
          "benchmark step counts")
    check(abs(S["bench4"]["speedup"] - S["bench4"]["mean_t_py"] / S["bench4"]["mean_t_c"]) < 1e-9,
          "bench4 speedup mismatch")
    for st_ in S["bench4"]["steps"]:
        check(abs(st_["t_c"] - 0) > 0, "bench4 step time zero")
    # cross-checks
    check(len(S["x8"]) == 9 and len(S["xh"]) == 4, "xcheck state counts")
    check(max(r["rhs_rel"] for r in S["x8"]) < 1e-12, "xcheck8d rhs_rel too large")
    check(max(r["worst_rel"] for r in S["xh"]) < 1e-90, "xcheck_hp residual too large")
    check(abs(S["flo"]["det_minus_1"]) < 1e-12, "floquet det_minus_1 too large")


# ---------------------------------------------------------------------------
# 2b. the two added orbits O1(1.5) (o1_m15) and O7(1.9) (o7_m19): 1:1 checks
#     against the certificate JSON, the summary JSON and the table rows
# ---------------------------------------------------------------------------

NEW_ORBITS = {
    "o1_m15": dict(
        name="O_1(1.5)", m3=1.5, T=17.858998670353458,
        E=-1.5645195294747396, mu=0.3115781759856982, steps=2438,
        crossings=16, interior=15, radius=1e-29, chain_width=1e-22,
        tol=1e-30, kr=3.9544542289918895e-05, hkr=3.5514451044092645e-05,
        link=1.6799118390255394e-25, tail=1e-30,
        jets=[1.4763758954392067e-18, 2.369856485530397e-10,
              0.026971280109137297],
        det=[-99.81235402179037, -98.12408905205403],
        alpha=[0.1062463973265136, 0.3879438634723727, 0.4214099447229198],
        s=[1.5706618893086275, -1.5244284729307327, -1.7610801331732004],
        krein=[-1, -1, 1], mg=0.07299112312536493,
        ag=0.011619478402227332, qd=0.3186620402319595,
        ind_steps=3650, ind_kr=0.00012088162526532626,
        ind_hkr=0.00010479970516691702,
        ind_contr=5.536160982084429e-26,
        ind_peak=1.6093804214583546e-25,
        ind_dphi=5.831081862884598,
        ind_chain_tol=1e-24, ind_width=1e-22),
    "o7_m19": dict(
        name="O_7(1.9)", m3=1.9, T=10.607321632949075,
        E=-1.7151224544468103, mu=0.14547563255263266, steps=1971,
        crossings=12, interior=11, radius=1e-29, chain_width=1e-22,
        tol=1e-34, kr=3.3113071265785238e-09, hkr=2.709574199473438e-10,
        link=1.4839822901021043e-24, tail=1e-34,
        jets=[1.6604479969646502e-21, 1.027016941271535e-11,
              0.04700056050205603],
        det=[-9.57840763986822, -9.500175328108144],
        alpha=[0.019490864106578534, 0.11018146812912977,
               0.4226965879984189],
        s=[1.98502112921097, 1.5395719051930181, -1.7686858842199922],
        krein=[-1, -1, 1], mg=0.12238819709853499,
        ag=0.019490864106578534, qd=0.12238819709853499,
        ind_steps=6401, ind_kr=4.035623872219809e-15,
        ind_hkr=4.241117712751999e-16,
        ind_contr=1.4041335960852745e-25,
        ind_peak=1.445665727013683e-24,
        ind_dphi=3.2329539942507495,
        ind_chain_tol=2e-24, ind_width=1e-22),
    "o21_m07": dict(
        name="O_21(0.7)", m3=0.7, T=21.27573080472063,
        E=-1.7632295634060555, mu=0.06952698101803835, steps=3504,
        crossings=20, interior=19, radius=1e-29, chain_width=1e-22,
        tol=1e-34, kr=3.5243144012118507e-08, hkr=1.694506766316597e-08,
        link=7.836806261726478e-25, tail=1e-34,
        jets=[1.4794473506046119e-21, 1.095502306220058e-11,
              0.061773200053721666],
        det=[-258.5054651361687, -251.6414729294164],
        alpha=[0.021016858216222137, 0.10834569982911722,
               0.4244779829500273],
        s=[1.9825873795556201, 1.5541941205940255, -1.7790253543393086],
        krein=[-1, -1, -1], mg=0.13195688858252122,
        ag=0.021016858216222137, qd=0.13195688858252122,
        ind_steps=8056, ind_kr=5.326522540176384e-10,
        ind_hkr=3.003663847487941e-10,
        ind_contr=2.936446881276232e-25,
        ind_peak=7.69074665211477e-25,
        ind_dphi=3.728238561993072,
        ind_chain_tol=2e-24, ind_width=1e-22),
    "o36_m09": dict(
        name="O_36(0.9)", m3=0.9, T=31.73108666954069,
        E=-1.6951208025814403, mu=0.14646064093031402, steps=4694,
        crossings=28, interior=27, radius=1e-29, chain_width=1e-22,
        tol=1e-34, kr=5.499484790368527e-09, hkr=1.7846800111448963e-09,
        link=4.349752345968139e-25, tail=1e-34,
        jets=[1.01189838254252e-21, 1.6704507497703565e-12,
              0.0019748768499994185],
        det=[-994.3137191112141, -994.1522242153983],
        alpha=[0.11337451395251467, 0.15939858503161625,
               0.42532809484006157],
        s=[1.513651921395752, 1.0780270191150605, -1.7838810458264038],
        krein=[-1, 1, 1], mg=0.04299622634849367,
        ag=0.0068435891756855926, qd=0.06316550706642711,
        ind_steps=7316, ind_kr=5.123343831928472e-09,
        ind_hkr=1.687250479112643e-09,
        ind_contr=1.0183295632717014e-25,
        ind_peak=4.243825344387521e-25,
        ind_dphi=8.15677659466782,
        ind_chain_tol=2e-24, ind_width=1e-22),
}


def _table_row(tabname, key):
    rows = split_rows((TABLES / tabname).read_text())
    for r in rows:
        if parse_name(r[0]) == key:
            return r
    return None


def _num(cell):
    v = parse_nums(cell)
    return v[0] if v else None


def check_new_orbits(S):
    """1:1 check of O1(1.5) and O7(1.9) against the certificate JSON, the
    independent-verifier JSON, summary_orbits.json and the generated table rows."""
    summ = json.loads((PKG / "data" / "summary_orbits.json").read_text())
    bytag = {r["tag"]: r for r in summ}
    for tag, x in NEW_ORBITS.items():
        d = S["certs"][tag]
        c, e, l, n, t4 = (d["cert"], d["cert"]["stages"]["1_existence"],
                          d["cert"]["stages"]["2_linear_stability"],
                          d["cert"]["stages"]["3_nonresonance"],
                          d["cert"]["stages"]["4_twist"])
        ind = d["ind"]
        key = (int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
        # --- certificate JSON 1:1
        check(c["verdict"] == "CERTIFIED"
              and all(v == "PASS" for v in c["stage_verdicts"].values()),
              f"{tag}: new-orbit certificate not CERTIFIED / 4 PASS")
        check(c["orbit"]["name"] == x["name"], f"{tag}: name {c['orbit']['name']}")
        check(float(c["orbit"]["masses"][2]) == x["m3"], f"{tag}: m3")
        check(close(arb_mid(c["orbit"]["angular_momentum_mu"]), x["mu"], rel_tol=1e-12),
              f"{tag}: mu")
        Tmid = float((Fraction(e["period"][0]) + Fraction(e["period"][1])) / 2)
        check(close(Tmid, x["T"], rel_tol=1e-12), f"{tag}: T {Tmid}")
        check(close(float(d["refined"]["E"]), x["E"], rel_tol=1e-12), f"{tag}: E")
        check(e["contour_steps"] == x["steps"], f"{tag}: steps")
        check(e["crossings"] == x["crossings"]
              and e["interior_crossings"] == x["interior"], f"{tag}: crossings")
        check(close(float(e["radius"]), x["radius"])
              and close(float(e["chain_width"]), x["chain_width"]),
              f"{tag}: radius / chain width")
        check(close(float(d["plan"]["tol"]), x["tol"]), f"{tag}: plan tol")
        check(close(e["krawczyk_ratio_float"], x["kr"], rel_tol=1e-12), f"{tag}: K/r")
        check(close(e["half_period_FixS_box"]["K_ratio_float"], x["hkr"], rel_tol=1e-12),
              f"{tag}: half K/r")
        check(close(hi_of(e["max_chain_link"]), x["link"], rel_tol=1e-12), f"{tag}: link")
        check(close(hi_of(e["time_tail_max"]), x["tail"], rel_tol=1e-12), f"{tag}: tail")
        jr = [hi_of(v) for v in e["jet_radii"]]
        check(all(close(jr[k], x["jets"][k], rel_tol=1e-12) for k in range(3)),
              f"{tag}: jet radii")
        check(all(close(t4["detD"][k], x["det"][k], rel_tol=1e-12) for k in range(2)),
              f"{tag}: detD")
        al = [mid_of(v) for v in l["alpha"]]
        ss = [mid_of(v) for v in l["s"]]
        order = sorted(range(3), key=lambda i: al[i])
        check(all(close(al[order[k]], x["alpha"][k], rel_tol=1e-12) for k in range(3)),
              f"{tag}: alpha")
        check(all(close(ss[order[k]], x["s"][k], rel_tol=1e-12) for k in range(3)),
              f"{tag}: s")
        check(list(l["krein_signs"]) == x["krein"], f"{tag}: krein")
        check(close(n["min_multiplier_gap_float"], x["mg"], rel_tol=1e-12),
              f"{tag}: mult gap")
        check(close(n["min_angle_gap_float"], x["ag"], rel_tol=1e-12),
              f"{tag}: angle gap")
        check(close(mid_of(n["quadratic_divisor_min"]), x["qd"], rel_tol=1e-12),
              f"{tag}: quad divisor")
        # --- independent stage-1 record and eps parameter
        check(ind["verdict"] == "PASS" and ind["bits"] == 235 and ind["order"] == 56,
              f"{tag}: independent verdict/bits/order")
        check(ind["steps"] == x["ind_steps"], f"{tag}: ind steps")
        check(close(ind["K_ratio_float"], x["ind_kr"], rel_tol=1e-12), f"{tag}: ind K/r")
        check(close(ind["half"]["K_ratio_float"], x["ind_hkr"], rel_tol=1e-12),
              f"{tag}: ind half K/r")
        check(close(ind["contraction"], x["ind_contr"], rel_tol=1e-12),
              f"{tag}: ind contraction")
        check(close(ind["peak_deviation_float"], x["ind_peak"], rel_tol=1e-12),
              f"{tag}: ind peak")
        check(close(ind["DPhi_minus_I_norm_float"], x["ind_dphi"], rel_tol=1e-12),
              f"{tag}: ind DPhi-I")
        check(close(ind["chain_tolerance_float"], x["ind_chain_tol"], rel_tol=1e-12),
              f"{tag}: ind chain tolerance")
        check(close(ind["chain_width_claim_float"], x["ind_width"], rel_tol=1e-12),
              f"{tag}: ind chain width claim")
        check(ind["K_inside"] and ind["S6K_inside"] and ind["period_inside_claim"],
              f"{tag}: ind inclusions")
        # --- summary_orbits.json
        r = bytag.get(tag)
        check(r is not None, f"{tag}: missing in summary_orbits.json")
        if r is not None:
            tolstr = "1e-30" if x["tol"] == 1e-30 else "1e-34"
            check(r["name"] == x["name"] and r["steps"] == x["steps"]
                  and close(r["krawczyk_ratio"], x["kr"], rel_tol=1e-12)
                  and close(r["half_krawczyk_ratio"], x["hkr"], rel_tol=1e-12)
                  and close(r["detD"][0], x["det"][0], rel_tol=1e-12)
                  and close(r["detD"][1], x["det"][1], rel_tol=1e-12)
                  and r["verdict"] == "CERTIFIED"
                  and r["ind"]["verdict"] == "PASS"
                  and r["ind"]["steps"] == x["ind_steps"]
                  and str(r["plan"]["tol"]) == tolstr,
                  f"{tag}: summary_orbits.json record")
        # --- generated table rows, cell by cell against the certificate JSON
        r0 = _table_row("tab_orbits.tex", key)
        check(r0 is not None, f"{tag}: missing row in tab_orbits")
        if r0 is not None:
            check(parse_nums(r0[1])[2] == x["m3"], f"{tag}: tab_orbits mass")
            check(close(_num(r0[2]), x["mu"], rel_tol=2e-3), f"{tag}: tab_orbits mu")
            check(close(_num(r0[3]), Tmid, abs_tol=6e-10), f"{tag}: tab_orbits T")
            check(close(_num(r0[4]), float(d["refined"]["E"]), abs_tol=6e-6),
                  f"{tag}: tab_orbits E")
            check(r0[5].strip() == f"{x['crossings']}/{x['interior']}",
                  f"{tag}: tab_orbits crossings")
            check(r0[6].strip() == "CERTIFIED" and r0[7].strip() == "PASS",
                  f"{tag}: tab_orbits verdict")
        r1 = _table_row("tab_stage1.tex", key)
        check(r1 is not None, f"{tag}: missing row in tab_stage1")
        if r1 is not None:
            check(int(_num(r1[1])) == x["steps"], f"{tag}: tab_stage1 steps")
            check(close(_num(r1[2]), x["radius"], rel_tol=1e-6), f"{tag}: tab_stage1 r")
            check(close(_num(r1[3]), x["chain_width"], rel_tol=1e-6),
                  f"{tag}: tab_stage1 w")
            check(up_ok(_num(r1[4]), x["kr"]), f"{tag}: tab_stage1 K/r")
            check(up_ok(_num(r1[5]), x["hkr"]), f"{tag}: tab_stage1 half K/r")
            check(up_ok(_num(r1[6]), x["link"]), f"{tag}: tab_stage1 link")
            check(up_ok(_num(r1[7]), x["tail"]), f"{tag}: tab_stage1 tail")
        r2 = _table_row("tab_stage23.tex", key)
        check(r2 is not None, f"{tag}: missing row in tab_stage23")
        if r2 is not None:
            av = parse_nums(r2[1]); sv = parse_nums(r2[2])
            check(len(av) == 3
                  and all(close(av[k], x["alpha"][k], abs_tol=6e-7) for k in range(3)),
                  f"{tag}: tab_stage23 alpha")
            check(len(sv) == 3
                  and all(close(sv[k], x["s"][k], abs_tol=6e-7) for k in range(3)),
                  f"{tag}: tab_stage23 s")
            check(r2[3].strip() == "(" + ",".join("+" if v > 0 else "-" for v in x["krein"]) + ")",
                  f"{tag}: tab_stage23 krein")
            check(down_ok(_num(r2[4]), x["mg"]), f"{tag}: tab_stage23 mult gap")
            check(down_ok(_num(r2[5]), x["ag"]), f"{tag}: tab_stage23 angle gap")
            check(close(_num(r2[6]), x["qd"], abs_tol=6e-4), f"{tag}: tab_stage23 quad")
        r3 = _table_row("tab_stage4.tex", key)
        check(r3 is not None, f"{tag}: missing row in tab_stage4")
        if r3 is not None:
            dd = parse_nums(r3[1])
            check(len(dd) == 2
                  and outward_interval_ok(dd[0], dd[1], x["det"][0], x["det"][1]),
                  f"{tag}: tab_stage4 detD")
            check(up_ok(_num(r3[2]), t4["detD_width"]), f"{tag}: tab_stage4 width")
            ctr = 0.5 * (x["det"][0] + x["det"][1])
            check(up_ok(_num(r3[3]), t4["detD_width"] / abs(ctr)),
                  f"{tag}: tab_stage4 rel width")
            check(r3[4].strip() == "yes", f"{tag}: tab_stage4 twist")
        r4 = _table_row("tab_independent.tex", key)
        check(r4 is not None, f"{tag}: missing row in tab_independent")
        if r4 is not None:
            check(int(_num(r4[1])) == 235 and int(_num(r4[2])) == x["ind_steps"],
                  f"{tag}: tab_independent bits/steps")
            check(r4[3].strip() == f"{x['crossings']}/{x['interior']}",
                  f"{tag}: tab_independent crossings")
            check(up_ok(_num(r4[4]), x["ind_contr"]), f"{tag}: tab_independent contraction")
            check(up_ok(_num(r4[5]), x["ind_peak"]), f"{tag}: tab_independent peak")
            check(up_ok(_num(r4[6]), x["ind_kr"]), f"{tag}: tab_independent K/r")
            check(up_ok(_num(r4[7]), x["ind_hkr"]), f"{tag}: tab_independent half K/r")
            check(r4[8].strip() == "PASS", f"{tag}: tab_independent verdict")
        r5 = _table_row("tab_params.tex", key)
        check(r5 is not None, f"{tag}: missing row in tab_params")
        if r5 is not None:
            check(close(_num(r5[1]), x["radius"], rel_tol=1e-6)
                  and close(_num(r5[2]), x["chain_width"], rel_tol=1e-6),
                  f"{tag}: tab_params r/w")
            check(int(_num(r5[3])) == 200 and int(_num(r5[4])) == 40
                  and int(_num(r5[5])) == 44, f"{tag}: tab_params bits/N/M")
            check(close(_num(r5[6]), x["tol"], rel_tol=1e-6), f"{tag}: tab_params tol")
            jp = parse_nums(r5[7])
            check(len(jp) == 3 and all(up_ok(jp[k], x["jets"][k]) for k in range(3)),
                  f"{tag}: tab_params jets")

    # O7(1.9) local tube tolerance 2e-24 (and O1 1e-24), recorded in JSON and paper
    src = (PKG / "main.tex").read_text()
    check(close(S["certs"]["o7_m19"]["ind"]["chain_tolerance_float"], 2e-24),
          "o7_m19: chain_tolerance_float is not 2e-24")
    check(close(S["certs"]["o7_m19"]["ind"]["chain_width_claim_float"], 1e-22),
          "o7_m19: chain_width_claim_float is not 1e-22")
    check(close(S["certs"]["o1_m15"]["ind"]["chain_tolerance_float"], 1e-24),
          "o1_m15: chain_tolerance_float is not 1e-24")
    for s_ in ("2\\times10^{-24}", "attic_indep_eps1e-24", "\\OsevenPeak", "\\OtwoonePeak",
               "\\OthreesixPeak", "\\OoneKr", "\\OsevenKr", "\\OtwooneKr", "\\OthreesixKr"):
        check(s_ in src, f"main.tex missing added-orbit marker {s_!r}")
    check(close(S["certs"]["o21_m07"]["ind"]["chain_tolerance_float"], 2e-24),
          "o21_m07: chain_tolerance_float is not 2e-24")
    check(close(S["certs"]["o21_m07"]["ind"]["chain_width_claim_float"], 1e-22),
          "o21_m07: chain_width_claim_float is not 1e-22")
    check(close(S["certs"]["o36_m09"]["ind"]["chain_tolerance_float"], 2e-24),
          "o36_m09: chain_tolerance_float is not 2e-24")
    check(close(S["certs"]["o36_m09"]["ind"]["chain_width_claim_float"], 1e-22),
          "o36_m09: chain_width_claim_float is not 1e-22")
    # integration of the added orbits in title, abstract, introduction, tables, conclusion
    am = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", src, re.S)
    abst = am.group(1) if am else ""
    check("ten spatial" in src, "title does not say ten spatial")
    check("Ten orbits" in abst and "All ten pass" in abst,
          "abstract does not say ten orbits")
    check("O_1(1.5)" in abst and "O_7(1.9)" in abst and "O_{21}(0.7)" in abst
          and "O_{36}(0.9)" in abst,
          "abstract missing added orbits")
    check("O_1(1.5)" in src and "O_7(1.9)" in src and "O_{21}(0.7)" in src
          and "O_{36}(0.9)" in src,
          "main.tex missing added orbits")
    check("ten of its rows" in src, "introduction count not updated to ten")
    check("over 10 orbits" in src, "tab:barrier not updated to 10 orbits")
    check("22{,}599$ over 10 orbits (655--4,694 each)" in src,
          "tab:barrier chain steps not updated")
    sec_c = src.split("\\section{Conclusion}")[-1]
    check("O_1(1.5)" in sec_c and "O_7(1.9)" in sec_c and "O_{21}(0.7)" in sec_c
          and "O_{36}(0.9)" in sec_c,
          "conclusion missing added orbits")
    cor = src.split("\\begin{corollary}")[-1].split("\\end{corollary}")[0]
    check("\\CntCertified{}" in cor, "corollary orbit count macro missing")


def check_extended(S):
    probe, rows = S["ext_probe"], S["ext_rows"]
    ext = json.loads((PKG / "data" / "summary_extended.json").read_text())
    check(len(probe) == 143 and ext["probe_rows"] == 143, "extended probe rows")
    check(sum(1 for x in probe if x.get("half_ok")) == 33 == ext["half_hits"],
          "extended half-period hits")
    check(len(rows) == 33 == ext["screened"], "extended screened rows")
    passing = [x for x in rows
               if x.get("elliptic") and x.get("gap_angle") is not None
               and float(x["gap_angle"]) >= 0.004 and float(x["rmin"]) > 0.045
               and float(x["cmin"]) < 1.0]
    check(len(passing) == 4 == ext["threshold_pass"], "extended threshold-pass rows")
    pnames = {(int(x["idx"]), round(float(x["m3"]), 6)) for x in passing}
    check(pnames == {(1, 1.5), (9, 1.0), (21, 0.7), (36, 0.9)},
          f"extended passing set {pnames}")
    st = {(r["idx"], round(r["m3"], 6)): r["status"] for r in ext["passing"]}
    check(st.get((1, 1.5)) == "CERTIFIED" and st.get((9, 1.0)) == "CERTIFIED"
          and st.get((21, 0.7)) == "CERTIFIED"
          and st.get((36, 0.9)) == "CERTIFIED",
          f"extended passing statuses {st}")
    check(ext["certified_pass"] == 4, "extended certified pass count")


# ---------------------------------------------------------------------------
# 3. table fragment parsing and comparison with JSON
# ---------------------------------------------------------------------------

def split_rows(tex: str):
    body = tex.split("\\midrule", 1)[1].split("\\bottomrule", 1)[0]
    rows = []
    for line in body.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.endswith("\\\\"):
            line = line[:-2]
        rows.append([c.strip() for c in line.split("&")])
    return rows


def parse_nums(cell: str):
    s = cell.replace("\\,", " ").replace("\\ ", " ").replace("$", " ")
    s = s.replace("{,}", "")
    s = s.replace("\\times10^{", "e").replace("10^{", "1e").replace("^{", "")
    s = s.replace("{", "").replace("}", "")
    s = s.replace("\\", " ")
    s = s.replace("−", "-").replace("–", "-")
    out = []
    for tok in re.findall(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", s):
        try:
            out.append(float(tok))
        except ValueError:
            pass
    return out


def close(x, y, abs_tol=0.0, rel_tol=0.0):
    return abs(x - y) <= abs_tol + rel_tol * max(abs(x), abs(y))


def up_ok(printed, exact):
    """printed is an upward rounding of exact (2-3 decimals of mantissa)."""
    return exact <= printed * 1.0000001 + 1e-300 and printed <= exact * 1.02 + 1e-300


def down_ok(printed, exact):
    return printed <= exact * 1.0000001 + 1e-300 and printed >= exact * 0.98 - 1e-300


def near_ok(printed, exact, rel=0.012, abs_tol=1e-300):
    return abs(printed - exact) <= rel * abs(exact) + abs_tol


def outward_interval_ok(p_lo, p_hi, e_lo, e_hi, slack=0.02):
    lo_ok = (p_lo <= e_lo + 1e-12 + 1e-9 * abs(e_lo)) and \
            ((e_lo - p_lo) <= slack * abs(e_lo) + 1e-15)
    hi_ok = (p_hi >= e_hi - 1e-12 - 1e-9 * abs(e_hi)) and \
            ((p_hi - e_hi) <= slack * abs(e_hi) + 1e-15)
    return lo_ok and hi_ok


def parse_name(cell):
    m = re.search(r"O_\{(\d+)\}\(([0-9.]+)\)", cell.replace("$", ""))
    return (int(m.group(1)), round(float(m.group(2)), 6)) if m else None


def rec_of(S, key):
    for tag, d in S["certs"].items():
        if (int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6)) == key:
            return tag, d
    return None, None


def check_tables(S):
    certs = S["certs"]
    order = sorted(certs.items(), key=lambda kv: (float(kv[1]["meta"]["m3"]), int(kv[1]["meta"]["idx"])))
    n_orb = len(order)

    # ---- tab_orbits
    rows = split_rows((TABLES / "tab_orbits.tex").read_text())
    check(len(rows) == n_orb, f"tab_orbits rows {len(rows)}")
    seen = set()
    for r, (tag, d) in zip(rows, order):
        key = parse_name(r[0])
        seen.add(key)
        meta = d["meta"]
        check(key == (int(meta["idx"]), round(float(meta["m3"]), 6)), f"tab_orbits name {r[0]}")
        masses = parse_nums(r[1])
        check(len(masses) == 3 and close(masses[0], 1.0) and close(masses[1], 1.0)
              and close(masses[2], float(meta["m3"])), f"{tag}: tab_orbits masses")
        e = d["cert"]["stages"]["1_existence"]
        mu = arb_mid(d["cert"]["orbit"]["angular_momentum_mu"])
        check(near_ok(parse_nums(r[2])[0], mu), f"{tag}: tab_orbits mu")
        lo_p, hi_p = Fraction(e["period"][0]), Fraction(e["period"][1])
        Tmid = float((lo_p + hi_p) / 2)
        check(close(parse_nums(r[3])[0], Tmid, abs_tol=6e-10), f"{tag}: tab_orbits T")
        Eref = float(d["refined"]["E"])
        check(close(parse_nums(r[4])[0], Eref, abs_tol=6e-6), f"{tag}: tab_orbits E")
        cr = r[5].split("/")
        check(int(cr[0]) == e["crossings"] and int(cr[1]) == e["interior_crossings"],
              f"{tag}: tab_orbits crossings")
        check(r[6].strip() == "CERTIFIED" and d["cert"]["verdict"] == "CERTIFIED",
              f"{tag}: tab_orbits verdict")
        ind_pass = (d["ind"].get("verdict") == "PASS") if not d["paths"]["pilot"] else \
            bool(d["ind"]["K_inside"] and d["ind"]["S6K_inside"] and d["ind"]["half"].get("ok"))
        check(r[7].strip() == "PASS" and ind_pass, f"{tag}: tab_orbits independent column")
    check(seen == {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                   for d in certs.values()}, "tab_orbits orbit set")

    # ---- tab_stage1
    rows = split_rows((TABLES / "tab_stage1.tex").read_text())
    check(len(rows) == n_orb, f"tab_stage1 rows {len(rows)}")
    for r, (tag, d) in zip(rows, order):
        e = d["cert"]["stages"]["1_existence"]
        check(int(parse_nums(r[1])[0]) == e["contour_steps"], f"{tag}: tab_stage1 steps")
        check(near_ok(parse_nums(r[2])[0], float(e["radius"])), f"{tag}: tab_stage1 box r")
        check(near_ok(parse_nums(r[3])[0], float(e["chain_width"])), f"{tag}: tab_stage1 chain w")
        check(up_ok(parse_nums(r[4])[0], e["krawczyk_ratio_float"]), f"{tag}: tab_stage1 K/r")
        check(up_ok(parse_nums(r[5])[0], e["half_period_FixS_box"]["K_ratio_float"]),
              f"{tag}: tab_stage1 half K/r")
        check(up_ok(parse_nums(r[6])[0], hi_of(e["max_chain_link"])), f"{tag}: tab_stage1 link")
        check(up_ok(parse_nums(r[7])[0], hi_of(e["time_tail_max"])), f"{tag}: tab_stage1 tail")
        cr = r[8].split("/")
        check(int(cr[0]) == e["crossings"] and int(cr[1]) == e["interior_crossings"],
              f"{tag}: tab_stage1 crossings")

    # ---- tab_stage23
    rows = split_rows((TABLES / "tab_stage23.tex").read_text())
    check(len(rows) == n_orb, f"tab_stage23 rows {len(rows)}")
    for r, (tag, d) in zip(rows, order):
        l = d["cert"]["stages"]["2_linear_stability"]
        n = d["cert"]["stages"]["3_nonresonance"]
        al_st = [mid_of(x) for x in l["alpha"]]
        s_st = [mid_of(x) for x in l["s"]]
        idx = sorted(range(3), key=lambda i: al_st[i])
        alpha = [al_st[i] for i in idx]
        s_ord = [s_st[i] for i in idx]
        av = parse_nums(r[1])
        check(len(av) == 3 and all(close(av[k], alpha[k], abs_tol=6e-7) for k in range(3)),
              f"{tag}: tab_stage23 alpha {av}")
        check(av == sorted(av), f"{tag}: tab_stage23 alpha not ascending")
        sv = parse_nums(r[2])
        check(len(sv) == 3 and all(close(sv[k], s_ord[k], abs_tol=6e-7) for k in range(3)),
              f"{tag}: tab_stage23 s {sv}")
        kr = "(" + ",".join("+" if x > 0 else "-" for x in l["krein_signs"]) + ")"
        check(r[3].strip() == kr, f"{tag}: tab_stage23 krein {r[3]} vs {kr}")
        check(down_ok(parse_nums(r[4])[0], n["min_multiplier_gap_float"]),
              f"{tag}: tab_stage23 mult gap")
        check(down_ok(parse_nums(r[5])[0], n["min_angle_gap_float"]),
              f"{tag}: tab_stage23 angle gap")
        check(close(parse_nums(r[6])[0], mid_of(n["quadratic_divisor_min"]), abs_tol=6e-4),
              f"{tag}: tab_stage23 quad min")

    # ---- tab_stage4
    rows = split_rows((TABLES / "tab_stage4.tex").read_text())
    check(len(rows) == n_orb, f"tab_stage4 rows {len(rows)}")
    for r, (tag, d) in zip(rows, order):
        t = d["cert"]["stages"]["4_twist"]
        dd = parse_nums(r[1])
        check(len(dd) == 2 and outward_interval_ok(dd[0], dd[1], t["detD"][0], t["detD"][1]),
              f"{tag}: tab_stage4 detD interval {dd} vs {t['detD']}")
        check(up_ok(parse_nums(r[2])[0], t["detD_width"]), f"{tag}: tab_stage4 width")
        c = 0.5 * (t["detD"][0] + t["detD"][1])
        check(up_ok(parse_nums(r[3])[0], t["detD_width"] / abs(c)), f"{tag}: tab_stage4 rel width")
        check(r[4].strip() == "yes" and t["twist_ok"] is True, f"{tag}: tab_stage4 twist")

    # ---- tab_independent
    rows = split_rows((TABLES / "tab_independent.tex").read_text())
    check(len(rows) == n_orb, f"tab_independent rows {len(rows)}")
    for r, (tag, d) in zip(rows, order):
        ind = d["ind"]
        pilot = d["paths"]["pilot"]
        if pilot:
            bits = int(re.search(r"(\d+)-bit", ind["arithmetic"]).group(1))
            order_v = int(re.search(r"ORDER=(\d+)", ind["arithmetic"]).group(1))
            contraction = ind["defect_norm_float"]
            verdict = "PASS" if (ind["K_inside"] and ind["S6K_inside"]
                                  and ind["half"].get("ok")) else "FAIL"
        else:
            bits, order_v = ind["bits"], ind["order"]
            contraction, verdict = ind["contraction"], ind["verdict"]
        check(int(parse_nums(r[1])[0]) == bits == 235, f"{tag}: tab_independent bits")
        check(int(parse_nums(r[2])[0]) == ind["steps"], f"{tag}: tab_independent steps")
        cr = r[3].split("/")
        check(int(cr[0]) == ind["crossings"], f"{tag}: tab_independent crossings")
        check(up_ok(parse_nums(r[4])[0], contraction), f"{tag}: tab_independent contraction")
        check(up_ok(parse_nums(r[5])[0], ind["peak_deviation_float"]),
              f"{tag}: tab_independent peak deviation")
        check(up_ok(parse_nums(r[6])[0], ind["K_ratio_float"]), f"{tag}: tab_independent K/r")
        check(up_ok(parse_nums(r[7])[0], ind["half"]["K_ratio_float"]),
              f"{tag}: tab_independent half K/r")
        check(r[8].strip() == "PASS" and verdict == "PASS", f"{tag}: tab_independent verdict")
        check(order_v == 56, f"{tag}: independent order 56")

    # ---- tab_params
    rows = split_rows((TABLES / "tab_params.tex").read_text())
    check(len(rows) == n_orb, f"tab_params rows {len(rows)}")
    for r, (tag, d) in zip(rows, order):
        e = d["cert"]["stages"]["1_existence"]
        check(near_ok(parse_nums(r[1])[0], float(e["radius"])), f"{tag}: tab_params box r")
        check(near_ok(parse_nums(r[2])[0], float(e["chain_width"])), f"{tag}: tab_params chain w")
        check(int(parse_nums(r[3])[0]) == e["precision_bits"], f"{tag}: tab_params prec")
        check(int(parse_nums(r[4])[0]) == e["time_terms"] == d["plan"]["N"], f"{tag}: tab_params N")
        check(int(parse_nums(r[5])[0]) == d["plan"]["M"], f"{tag}: tab_params M")
        check(near_ok(parse_nums(r[6])[0], float(d["plan"]["tol"])), f"{tag}: tab_params tol")
        jr = parse_nums(r[7])
        check(len(jr) == 3 and all(up_ok(jr[k], hi_of(e["jet_radii"][k])) for k in range(3)),
              f"{tag}: tab_params jet radii {jr}")

    # ---- tab_candidates
    rows = split_rows((TABLES / "tab_candidates.tex").read_text())
    check(len(rows) == len(S["cands"]), f"tab_candidates rows {len(rows)}")
    cert_keys = {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                 for d in certs.values()}
    pend_keys = {(int(S["reg"][t]["idx"]), round(float(S["reg"][t]["m3"]), 6))
                 for t in S["pending"]}
    for r in rows:
        key = parse_name(r[0])
        c = next((c for c in S["cands"]
                  if (int(c["idx"]), round(float(c["m3"]), 6)) == key), None)
        check(c is not None, f"tab_candidates unknown row {r[0]}")
        if c is None:
            continue
        check(close(parse_nums(r[1])[0], float(c["T"]), abs_tol=6e-7), f"tab_candidates T {key}")
        check(close(parse_nums(r[2])[0], float(c["cmin"]), abs_tol=6e-5), f"tab_candidates cap {key}")
        check(close(parse_nums(r[3])[0], float(c["gap"]), abs_tol=6e-6), f"tab_candidates gap {key}")
        check(close(parse_nums(r[4])[0], float(c["rmin"]), abs_tol=6e-5), f"tab_candidates rmin {key}")
        check(close(parse_nums(r[5])[0], float(c["bdot"]), abs_tol=6e-4), f"tab_candidates bdot {key}")
        exp = "CERTIFIED" if key in cert_keys else ("pending" if key in pend_keys else "out")
        check(r[6].strip() == exp, f"tab_candidates status {key} {r[6]} vs {exp}")
    keys_tab = {parse_name(r[0]) for r in rows}
    check(keys_tab == {(int(c["idx"]), round(float(c["m3"]), 6)) for c in S["cands"]},
          "tab_candidates row set")

    # ---- tab_excl
    rows = split_rows((TABLES / "tab_excl.tex").read_text())
    check(len(rows) == 5, f"tab_excl rows {len(rows)}")
    def _cand_status(c):
        key = (int(c["idx"]), round(float(c["m3"]), 6))
        if key in cert_keys:
            return "CERTIFIED"
        if key in pend_keys:
            return "pending"
        return "out"
    out_cands = [c for c in S["cands"] if _cand_status(c) == "out"]
    gap_fail = [c for c in out_cands if float(c["gap"]) < 0.004]
    rmin_fail = [c for c in out_cands if float(c["rmin"]) <= 0.045]
    both = [c for c in out_cands if float(c["gap"]) < 0.004 and float(c["rmin"]) <= 0.045]
    gap_only = [c for c in out_cands if float(c["gap"]) < 0.004 and float(c["rmin"]) > 0.045]
    rmin_only = [c for c in out_cands if float(c["gap"]) >= 0.004 and float(c["rmin"]) <= 0.045]
    check(len(out_cands) == len(gap_fail) + len(rmin_fail) - len(both),
          "exclusion overlap count")
    check(len(both) + len(gap_only) + len(rmin_only) == len(out_cands),
          "exclusion partition count")
    exp_rows = [
        ("gap", len(gap_fail), min(c["gap"] for c in gap_fail), max(c["gap"] for c in gap_fail)),
        ("rmin", len(rmin_fail), min(c["rmin"] for c in rmin_fail), max(c["rmin"] for c in rmin_fail)),
        ("both", len(both), None, None),
        ("gap_only", len(gap_only), None, None),
        ("rmin_only", len(rmin_only), None, None),
    ]
    for r, (lab, n, lo, hi) in zip(rows, exp_rows):
        check(int(parse_nums(r[1])[0]) == n, f"tab_excl count {lab}")
        if lo is None:
            check("---" in r[2] and "---" in r[3], f"tab_excl dash {lab}")
        else:
            check(close(parse_nums(r[2])[0], lo, abs_tol=6e-5), f"tab_excl min {lab}")
            check(close(parse_nums(r[3])[0], hi, abs_tol=6e-5), f"tab_excl max {lab}")
    check("0.004" in rows[0][0] and "0.045" in rows[1][0], "tab_excl thresholds")

    # ---- tab_bench_ops
    OPS = [("series\\_ext arb, $N=40$", 227.0, 73.0, "ms", 3.1),
           ("series\\_ext acb, $M=44$", 153.0, 141.0, "ms", 1.1),
           ("fixed8, degree 1", 0.054, 0.034, "s", 1.61),
           ("fixed8, degree 2", 0.899, 0.373, "s", 2.41),
           ("fixed8, degree 3", 6.32, 2.36, "s", 2.67)]
    rows = split_rows((TABLES / "tab_bench_ops.tex").read_text())
    check(len(rows) == 5, f"tab_bench_ops rows {len(rows)}")
    for r, (lab, py, cc, unit, sp) in zip(rows, OPS):
        check(r[0].strip() == lab, f"tab_bench_ops label {r[0]}")
        v = parse_nums(r[1]); w = parse_nums(r[2]); s_ = parse_nums(r[3])
        check(len(v) == 1 and close(v[0], py, rel_tol=0.002), f"tab_bench_ops py {lab}")
        check(len(w) == 1 and close(w[0], cc, rel_tol=0.002), f"tab_bench_ops c {lab}")
        check(len(s_) == 1 and close(s_[0], sp, rel_tol=0.002), f"tab_bench_ops speedup {lab}")
        # reported speedup consistent with the rounded times within 6%
        check(abs(sp - py / cc) / (py / cc) < 0.06, f"tab_bench_ops speedup ratio {lab}")
        check(r[1].strip().endswith(unit) or ("\\," + unit) in r[1] or "ms" in r[1] or "s" in r[1],
              f"tab_bench_ops unit {lab}")

    # ---- tab_bench_step
    rows = split_rows((TABLES / "tab_bench_step.tex").read_text())
    check(len(rows) == 5, f"tab_bench_step rows {len(rows)}")
    for r, st_ in zip(rows[:4], S["bench4"]["steps"]):
        check(int(parse_nums(r[0])[0]) == st_["step"], "tab_bench_step step number")
        check(close(parse_nums(r[1])[0], st_["t_c"], abs_tol=0.006), "tab_bench_step C time")
        check(close(parse_nums(r[2])[0], st_["t_py"], abs_tol=0.006), "tab_bench_step py time")
        check(close(parse_nums(r[3])[0], st_["t_py"] / st_["t_c"], abs_tol=0.011),
              "tab_bench_step speedup")
    mr = rows[4]
    check(mr[0].strip() == "mean", "tab_bench_step mean row")
    check(close(parse_nums(mr[1])[0], S["bench4"]["mean_t_c"], abs_tol=0.0011), "tab_bench_step mean C")
    check(close(parse_nums(mr[2])[0], S["bench4"]["mean_t_py"], abs_tol=0.0011), "tab_bench_step mean py")
    check(close(parse_nums(mr[3])[0], S["bench4"]["speedup"], abs_tol=0.006), "tab_bench_step mean speedup")

    # ---- tab_regression
    REG = [("D jet", 3762816, 3760358, 3762816, 0.0, 2.47e-32),
           ("yenc", 22944, 22944, 22944, 0.0, 0.0),
           ("diag", 11472, 9947, 9947, 5.78e-48, 0.0),
           ("dist", 2868, 2868, 2868, None, None)]
    rows = split_rows((TABLES / "tab_regression.tex").read_text())
    check(len(rows) == 4, f"tab_regression rows {len(rows)}")
    for r, (lab, n, b, dsp, mc, mr_) in zip(rows, REG):
        check(lab in r[0].replace("$", ""), f"tab_regression label {r[0]}")
        check(int(parse_nums(r[1])[0]) == n, f"tab_regression intervals {lab}")
        check(int(parse_nums(r[2])[0]) == b, f"tab_regression bit exact {lab}")
        check(int(parse_nums(r[3])[0]) == dsp, f"tab_regression display {lab}")
        check(b <= n and dsp <= n, f"tab_regression counts {lab}")
        if mc is None:
            check("---" in r[4] and "---" in r[5], f"tab_regression dashes {lab}")
        else:
            if mc == 0:
                check(parse_nums(r[4])[0] == 0, f"tab_regression centre zero {lab}")
            else:
                check(close(parse_nums(r[4])[0], mc, rel_tol=0.02), f"tab_regression centre {lab}")
            if mr_ == 0:
                check(parse_nums(r[5])[0] == 0, f"tab_regression radius zero {lab}")
            else:
                check(close(parse_nums(r[5])[0], mr_, rel_tol=0.02), f"tab_regression radius {lab}")
    # bit-exact fraction is 99.93%
    frac = REG[0][2] / REG[0][1]
    check(abs(frac * 100 - 99.93) < 0.01, f"regression bit exact fraction {frac}")

    # ---- tab_tol
    rows = split_rows((TABLES / "tab_tol.tex").read_text())
    check(len(rows) == 2, f"tab_tol rows {len(rows)}")
    if S["attic"] is not None:
        at = S["attic"]
        fa1 = at["cert"]["stages"]["1_existence"]
        fa4 = at["cert"]["stages"]["4_twist"]
        fin = certs["o4_m20"]
        fe1 = fin["cert"]["stages"]["1_existence"]
        fe4 = fin["cert"]["stages"]["4_twist"]
        r0, r1 = rows
        check(near_ok(parse_nums(r0[0])[0], 1e-30), "tab_tol tol row 0")
        check(int(parse_nums(r0[1])[0]) == fa1["contour_steps"] == 1751, "tab_tol steps row 0")
        check(up_ok(parse_nums(r0[2])[0], fa1["krawczyk_ratio_float"]), "tab_tol Kr row 0")
        check(near_ok(parse_nums(r0[3])[0], hi_of(fa1["jet_radii"][2])), "tab_tol jet3 row 0")
        dd = parse_nums(r0[4])
        check(len(dd) == 2 and outward_interval_ok(dd[0], dd[1], fa4["detD"][0], fa4["detD"][1]),
              "tab_tol detD row 0")
        check(dd[0] <= 0 <= dd[1], "tab_tol row 0 detD should straddle zero")
        check(r0[5].strip() == "FAIL", "tab_tol verdict row 0")
        check(near_ok(parse_nums(r1[0])[0], 1e-34), "tab_tol tol row 1")
        check(int(parse_nums(r1[1])[0]) == fe1["contour_steps"] == 1892, "tab_tol steps row 1")
        check(up_ok(parse_nums(r1[2])[0], fe1["krawczyk_ratio_float"]), "tab_tol Kr row 1")
        check(near_ok(parse_nums(r1[3])[0], hi_of(fe1["jet_radii"][2])), "tab_tol jet3 row 1")
        dd = parse_nums(r1[4])
        check(len(dd) == 2 and outward_interval_ok(dd[0], dd[1], fe4["detD"][0], fe4["detD"][1]),
              "tab_tol detD row 1")
        check(not (dd[0] <= 0 <= dd[1]), "tab_tol row 1 detD should exclude zero")
        check(r1[5].strip() == "PASS", "tab_tol verdict row 1")
        # ratio 8352
        ratio = hi_of(fa1["jet_radii"][2]) / hi_of(fe1["jet_radii"][2])
        check(abs(ratio / 8352 - 1) < 0.02, f"jet drop ratio {ratio}")


# ---------------------------------------------------------------------------
# 4. macros and main.tex checks
# ---------------------------------------------------------------------------

def parse_macros():
    txt = (TABLES / "macros.tex").read_text()
    M = {}
    for m in re.finditer(r"\\newcommand\{\\([A-Za-z]+)\}\{(.*)\}\s*$", txt, re.M):
        val = m.group(2)
        M[m.group(1)] = val
    return M


def macro_num(val):
    s = val.replace("\\ensuremath{", "").replace("{,}", "").replace("}", "")
    v = parse_nums(s)
    return v[0] if v else None


def check_macros(S):
    M = parse_macros()
    certs = S["certs"]
    recs = list(certs.items())
    n_cert = len(recs)
    ind_pass = 0
    for tag, d in recs:
        if d["paths"]["pilot"]:
            ind_pass += 1 if (d["ind"]["K_inside"] and d["ind"]["S6K_inside"]
                              and d["ind"]["half"].get("ok")) else 0
        else:
            ind_pass += 1 if d["ind"]["verdict"] == "PASS" else 0
    E = {}
    E["CntCertified"] = n_cert
    E["CntIndepPass"] = ind_pass
    E["CntPending"] = len(S["pending"])
    E["CntCandidates"] = len(S["cands"])
    E["CntCandCert"] = sum(1 for c in S["cands"]
                           if (int(c["idx"]), round(float(c["m3"]), 6)) in
                           {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                            for d in certs.values()})
    E["CntCandOut"] = sum(1 for c in S["cands"]
                          if (int(c["idx"]), round(float(c["m3"]), 6)) not in
                          ({(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                            for d in certs.values()} |
                           {(int(S["reg"][t]["idx"]), round(float(S["reg"][t]["m3"]), 6))
                            for t in S["pending"]}))
    steps = [d["cert"]["stages"]["1_existence"]["contour_steps"] for _, d in recs]
    E["SumSteps"] = sum(steps)
    E["MinSteps"] = min(steps)
    E["MaxSteps"] = max(steps)
    kr = [d["cert"]["stages"]["1_existence"]["krawczyk_ratio_float"] for _, d in recs]
    hkr = [d["cert"]["stages"]["1_existence"]["half_period_FixS_box"]["K_ratio_float"]
           for _, d in recs]
    E["MinKr"] = min(kr); E["MaxKr"] = max(kr)
    E["MinHalfKr"] = min(hkr); E["MaxHalfKr"] = max(hkr)
    det = [d["cert"]["stages"]["4_twist"]["detD"] for _, d in recs]
    det_abs = [min(abs(x[0]), abs(x[1])) for x in det]
    detw = [d["cert"]["stages"]["4_twist"]["detD_width"] for _, d in recs]
    detrel = [d["cert"]["stages"]["4_twist"]["detD_width"] /
              abs(0.5 * (d["cert"]["stages"]["4_twist"]["detD"][0] +
                         d["cert"]["stages"]["4_twist"]["detD"][1])) for _, d in recs]
    E["MinDetDAbs"] = min(det_abs)
    E["MaxDetDAbs"] = max(det_abs)
    E["MaxDetDRel"] = max(detrel)
    T = [mid_of(d["cert"]["stages"]["1_existence"]["period"]) for _, d in recs]
    mu = [arb_mid(d["cert"]["orbit"]["angular_momentum_mu"]) for _, d in recs]
    E["MinT"] = min(T); E["MaxT"] = max(T)
    E["MinMu"] = min(mu); E["MaxMu"] = max(mu)
    jr = [[hi_of(x) for x in d["cert"]["stages"]["1_existence"]["jet_radii"]] for _, d in recs]
    E["MaxJetOne"] = max(x[0] for x in jr)
    E["MaxJetTwo"] = max(x[1] for x in jr)
    E["MinJetThree"] = min(x[2] for x in jr)
    E["MaxJetThree"] = max(x[2] for x in jr)
    ag = [d["cert"]["stages"]["3_nonresonance"]["min_angle_gap_float"] for _, d in recs]
    mg = [d["cert"]["stages"]["3_nonresonance"]["min_multiplier_gap_float"] for _, d in recs]
    qd = [mid_of(d["cert"]["stages"]["3_nonresonance"]["quadratic_divisor_min"]) for _, d in recs]
    E["MinAngleGap"] = min(ag); E["MaxAngleGap"] = max(ag)
    E["MinMultGap"] = min(mg); E["MaxMultGap"] = max(mg)
    E["MinQuad"] = min(qd); E["MaxQuad"] = max(qd)
    def_ind = []
    for tag, d in recs:
        ind = d["ind"]
        if d["paths"]["pilot"]:
            def_ind.append(dict(contr=ind["defect_norm_float"], peak=ind["peak_deviation_float"],
                                kr=ind["K_ratio_float"], hkr=ind["half"]["K_ratio_float"],
                                steps=ind["steps"], defect=ind["defect_max_float"],
                                tail=ind["time_tail_max_float"],
                                selftest=ind["selftest"]["field_expr_maxabs_float"],
                                dphi=ind["DPhi_minus_I_norm_float"], prove=ind["seconds_prove"]))
        else:
            def_ind.append(dict(contr=ind["contraction"], peak=ind["peak_deviation_float"],
                                kr=ind["K_ratio_float"], hkr=ind["half"]["K_ratio_float"],
                                steps=ind["steps"], defect=ind["defect_max_float"],
                                tail=ind["time_tail_max_float"],
                                selftest=ind["selftest"]["field_expr_maxabs_float"],
                                dphi=ind["DPhi_minus_I_norm_float"], prove=ind["seconds_prove"]))
    E["MinContraction"] = min(x["contr"] for x in def_ind)
    E["MaxContraction"] = max(x["contr"] for x in def_ind)
    E["MinPeakDev"] = min(x["peak"] for x in def_ind)
    E["MaxPeakDev"] = max(x["peak"] for x in def_ind)
    E["MinIndepKr"] = min(x["kr"] for x in def_ind)
    E["MaxIndepKr"] = max(x["kr"] for x in def_ind)
    E["MinIndepHalfKr"] = min(x["hkr"] for x in def_ind)
    E["MaxIndepHalfKr"] = max(x["hkr"] for x in def_ind)
    E["SumIndepSteps"] = sum(x["steps"] for x in def_ind)
    E["MinIndepSteps"] = min(x["steps"] for x in def_ind)
    E["MaxIndepSteps"] = max(x["steps"] for x in def_ind)
    E["IndepSelftestMax"] = max(x["selftest"] for x in def_ind)
    E["MinIndepDPhi"] = min(x["dphi"] for x in def_ind)
    E["MaxIndepDPhi"] = max(x["dphi"] for x in def_ind)
    E["MaxProveSec"] = max(x["prove"] for x in def_ind)
    E["MaxIndepDefect"] = max(x["defect"] for x in def_ind)
    E["MaxIndepTail"] = max(x["tail"] for x in def_ind)
    E["MaxSymGap"] = max(max(max(abs(lo_of(g)), abs(hi_of(g)))
                             for g in d["cert"]["stages"]["4_twist"]["symmetry_gap"])
                         for _, d in recs)
    E["MaxUniformRadius"] = max(mid_of(d["cert"]["stages"]["4_twist"]["uniform_cubic_radius"])
                                for _, d in recs)
    # per-orbit macros of the added orbits (rounded table values)
    for tg, pref in (("o1_m15", "Oone"), ("o7_m19", "Oseven"), ("o21_m07", "Otwoone"),
                     ("o36_m09", "Othreesix")):
        d = certs[tg]
        e1 = d["cert"]["stages"]["1_existence"]
        s4 = d["cert"]["stages"]["4_twist"]
        ind_ = d["ind"]
        E[f"{pref}T"] = mid_of(e1["period"])
        E[f"{pref}Mu"] = arb_mid(d["cert"]["orbit"]["angular_momentum_mu"])
        E[f"{pref}Steps"] = e1["contour_steps"]
        E[f"{pref}Kr"] = e1["krawczyk_ratio_float"]
        E[f"{pref}HalfKr"] = e1["half_period_FixS_box"]["K_ratio_float"]
        for k, nm in enumerate(("One", "Two", "Three")):
            E[f"{pref}Jet{nm}"] = hi_of(e1["jet_radii"][k])
        E[f"{pref}DetLo"] = float(s4["detD"][0])
        E[f"{pref}DetHi"] = float(s4["detD"][1])
        E[f"{pref}IndSteps"] = ind_["steps"]
        E[f"{pref}IndKr"] = ind_["K_ratio_float"]
        E[f"{pref}IndHalf"] = ind_["half"]["K_ratio_float"]
    E["OsevenPeak"] = certs["o7_m19"]["ind"]["peak_deviation_float"]
    E["OtwoonePeak"] = certs["o21_m07"]["ind"]["peak_deviation_float"]
    E["OthreesixPeak"] = certs["o36_m09"]["ind"]["peak_deviation_float"]
    o7c = next(c for c in S["cands"]
               if (int(c["idx"]), round(float(c["m3"]), 6)) == (7, 1.9))
    E["OsevenGap"] = float(o7c["gap"])
    E["OsevenRmin"] = float(o7c["rmin"])
    E["OsevenCap"] = float(o7c["cmin"])
    # extended-screening macros (from screen_ext_probe_15_40 / screen_ext_candidates)
    ext_rows = S["ext_rows"]
    def _er(i, m):
        return next(x for x in ext_rows
                    if int(x["idx"]) == i
                    and round(float(x["m3"]), 6) == round(m, 6))
    e21, e36, e13 = _er(21, 0.7), _er(36, 0.9), _er(13, 0.9)
    ext_pass = [x for x in ext_rows
                if x.get("elliptic") and x.get("gap_angle") is not None
                and float(x["gap_angle"]) >= 0.004 and float(x["rmin"]) > 0.045
                and float(x["cmin"]) < 1.0]
    cert_keys_e = {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                   for _, d in recs}
    E.update({
        "ExtRows": len(S["ext_probe"]),
        "ExtHalfHits": sum(1 for x in S["ext_probe"] if x.get("half_ok")),
        "ExtScreened": len(ext_rows),
        "ExtThresholdPass": len(ext_pass),
        "ExtCertified": sum(1 for x in ext_pass
                            if (int(x["idx"]), round(float(x["m3"]), 6)) in cert_keys_e),
        "ExtTwoOneGap": float(e21["gap_angle"]),
        "ExtTwoOneRmin": float(e21["rmin"]),
        "ExtTwoOneCap": float(e21["cmin"]),
        "ExtThreeSixGap": float(e36["gap_angle"]),
        "ExtThreeSixRmin": float(e36["rmin"]),
        "ExtThreeSixCap": float(e36["cmin"]),
        "ExtOneThreeGap": float(e13["gap_angle"]),
        "ExtOneThreeRmin": float(e13["rmin"]),
        "ExtOneThreeCap": float(e13["cmin"]),
    })
    cert_pass = [c for c in S["cands"]
                 if (int(c["idx"]), round(float(c["m3"]), 6)) in cert_keys_e
                 and float(c["gap"]) >= 0.004 and float(c["rmin"]) > 0.045]
    E.update({
        "CntCandCertPass": len(cert_pass),
        "MinGapCertPass": min(float(c["gap"]) for c in cert_pass),
        "MinRminCertPass": min(float(c["rmin"]) for c in cert_pass),
        "MinCminCertPass": min(float(c["cmin"]) for c in cert_pass),
    })
    # catalogue counts
    E["CatRows"] = 10059; E["CatStable"] = 1996; E["CatUnstable"] = 8063
    E["CatShort"] = 40; E["CatHalf"] = len(S["half"]); E["CatScreenRows"] = len(S["scr"])
    # signed/rounded directions: check numeric equality within 2%
    for k, v in E.items():
        check(k in M, f"macro missing: {k}")
        if k not in M:
            continue
        mv = macro_num(M[k])
        check(mv is not None, f"macro {k}: non-numeric value {M[k]}")
        if mv is None:
            continue
        if isinstance(v, int) and abs(v) >= 100:
            check(abs(mv - v) <= 1e-6, f"macro {k}: {mv} != {v}")
        else:
            check(close(mv, v, rel_tol=0.022, abs_tol=1e-12), f"macro {k}: {mv} vs {v}")
    # strings / exact macros
    check(M.get("PlanPrec") == "200" and M.get("PlanTerms") == "40"
          and M.get("PlanTailTerms") == "44", "Plan macros")
    check(M.get("IndepBits") == "235" and M.get("IndepOrder") == "56"
          and M.get("IndepTangent") == "55", "independent verifier macros")
    # derived xcheck/floquet macros
    x8, xh, flo = S["x8"], S["xh"], S["flo"]
    xm = {
        "XcheckRhs": max(r["rhs_rel"] for r in x8),
        "XcheckDr": max(r["traj_dr"] for r in x8),
        "XcheckDv": max(r["traj_dv"] for r in x8),
        "XcheckTrajL": max(r["traj_dL"] for r in x8),
        "XcheckHpRel": max(r["worst_rel"] for r in xh),
        "XcheckHpD": max(row["dH"] for r in xh for row in r["rows"]),
        "XcheckHpM": max(row["dMnorm"] for r in xh for row in r["rows"]),
        "FloquetSymp": flo["symplectic_residual"],
        "FloquetDet": flo["det_minus_1"],
    }
    for k, v in xm.items():
        check(k in M and close(macro_num(M[k]), v, rel_tol=0.03), f"macro {k}: {M.get(k)} vs {v}")
    # engine macros
    b4, b10 = S["bench4"], S["bench10"]
    em = {
        "MeanTC": b4["mean_t_c"], "MeanTPy": b4["mean_t_py"],
        "SpeedupStep": b4["speedup"],
        "MaxStepSpeedup": max(x["t_py"] / x["t_c"] for x in b4["steps"]),
        "MeanTCten": sum(s["t_c"] for s in b10["steps"]) / len(b10["steps"]),
        "TenMin": min(s["t_c"] for s in b10["steps"]),
        "TenMax": max(s["t_c"] for s in b10["steps"]),
    }
    for k, v in em.items():
        check(k in M and close(macro_num(M[k]), v, rel_tol=0.02), f"macro {k}")
    # O4 tol macros
    if S["attic"] is not None:
        fa1 = S["attic"]["cert"]["stages"]["1_existence"]
        fe1 = certs["o4_m20"]["cert"]["stages"]["1_existence"]
        tm = {
            "OfourAtTolThirtySteps": fa1["contour_steps"],
            "OfourAtTolThirtyFourSteps": fe1["contour_steps"],
            "OfourAtTolThirtyKr": fa1["krawczyk_ratio_float"],
            "OfourAtTolThirtyFourKr": fe1["krawczyk_ratio_float"],
            "OfourAtTolThirtyJet": hi_of(fa1["jet_radii"][2]),
            "OfourAtTolThirtyFourJet": hi_of(fe1["jet_radii"][2]),
            "OfourJetDrop": hi_of(fa1["jet_radii"][2]) / hi_of(fe1["jet_radii"][2]),
        }
        for k, v in tm.items():
            check(k in M and close(macro_num(M[k]), v, rel_tol=0.03), f"macro {k}: {M.get(k)} vs {v}")
        fa4 = S["attic"]["cert"]["stages"]["4_twist"]
        fe4 = certs["o4_m20"]["cert"]["stages"]["4_twist"]
        dd_exp = {
            "OfourThirtyDetLo": float(fa4["detD"][0]),
            "OfourThirtyDetHi": float(fa4["detD"][1]),
            "OfourThirtyFourDetLo": float(fe4["detD"][0]),
            "OfourThirtyFourDetHi": float(fe4["detD"][1]),
        }
        for k, v in dd_exp.items():
            check(k in M and close(macro_num(M[k]), v, rel_tol=0.022, abs_tol=1e-4),
                  f"macro {k}: {M.get(k)} vs {v}")
        check(float(M["OfourThirtyDetLo"]) <= 0 <= float(M["OfourThirtyDetHi"]),
              "failed tol detD macro should straddle zero")
        check(not (float(M["OfourThirtyFourDetLo"]) <= 0 <= float(M["OfourThirtyFourDetHi"])),
              "final tol detD macro should exclude zero")

    # screening-exclusion accounting (the 10 excluded candidates only)
    cert_keys_m = {(int(d["meta"]["idx"]), round(float(d["meta"]["m3"]), 6))
                   for d in certs.values()}
    pend_keys_m = {(int(S["reg"][t]["idx"]), round(float(S["reg"][t]["m3"]), 6))
                   for t in S["pending"]}
    ex_out = [c for c in S["cands"]
              if (int(c["idx"]), round(float(c["m3"]), 6)) not in (cert_keys_m | pend_keys_m)]
    ex_gap = [c for c in ex_out if float(c["gap"]) < 0.004]
    ex_rmin = [c for c in ex_out if float(c["rmin"]) <= 0.045]
    ex_both = [c for c in ex_out if float(c["gap"]) < 0.004 and float(c["rmin"]) <= 0.045]
    ex_gap_only = [c for c in ex_out if float(c["gap"]) < 0.004 and float(c["rmin"]) > 0.045]
    ex_rmin_only = [c for c in ex_out if float(c["gap"]) >= 0.004 and float(c["rmin"]) <= 0.045]
    ex_expected = {
        "ExclTotal": len(ex_out),
        "ExclGapCount": len(ex_gap),
        "ExclRminCount": len(ex_rmin),
        "ExclBothCount": len(ex_both),
        "ExclGapOnlyCount": len(ex_gap_only),
        "ExclRminOnlyCount": len(ex_rmin_only),
        "ExclGapMin": min(float(c["gap"]) for c in ex_gap),
        "ExclGapBelowMax": max(float(c["gap"]) for c in ex_gap),
        "ExclRminMin": min(float(c["rmin"]) for c in ex_rmin),
        "ExclRminBelowMax": max(float(c["rmin"]) for c in ex_rmin),
        "ExclGapMax": max(float(c["gap"]) for c in ex_out),
        "ExclRminMax": max(float(c["rmin"]) for c in ex_out),
    }
    for k, v in ex_expected.items():
        check(k in M, f"macro missing: {k}")
        if k in M:
            check(close(macro_num(M[k]), float(v), rel_tol=0.022, abs_tol=1e-12),
                  f"macro {k}: {macro_num(M[k])} vs {v}")
    check(int(M["ExclBothCount"]) + int(M["ExclGapOnlyCount"]) + int(M["ExclRminOnlyCount"])
          == int(M["ExclTotal"]), "exclusion macro partition")
    check(int(M["ExclGapCount"]) + int(M["ExclRminCount"]) - int(M["ExclBothCount"])
          == int(M["ExclTotal"]), "exclusion macro overlap")
    check(float(M["ExclGapBelowMax"]) < 0.004 and float(M["ExclRminBelowMax"]) <= 0.045,
          "exclusion boundary macros")
    check(float(M["MinGapCertified"]) >= 0.004
          and abs(float(M["MinRminCertified"]) - 0.0445) < 1e-4,
          "certified minima: gap >= 0.004, r_min = 0.0445 (O7 below the filter)")
    check(float(M["MinRminCertPass"]) > 0.045 and float(M["MinCminCertPass"]) >= 0.18
          and int(M["CntCandCertPass"]) == 5,
          "five certified candidates pass both screening thresholds")
    check(float(M["OsevenRmin"]) <= 0.045 and float(M["OsevenGap"]) >= 0.004,
          "O7(1.9) below the r_min filter but with gap above threshold")

    # every macro used in main.tex must be defined or a standard command
    src = (PKG / "main.tex").read_text()
    used = set(re.findall(r"\\([A-Z][A-Za-z]+)", src))
    latex_ok = {"Big", "Bigl", "Bigr", "Lambda", "Phi", "Psi", "Rea", "Sigma",
                "Delta", "Gamma", "Omega", "Theta", "Pi", "Chi", "Xi", "Upsilon",
                "DeclareMathOperator"}
    undefined = sorted(used - set(M) - latex_ok)
    check(not undefined, f"undefined macros used in main.tex: {undefined}")

    # structural counts in the text
    check("128 such $k$" in src, "main.tex should state 128 k vectors")
    check(len([k for k in __import__("itertools").product(range(-4, 5), repeat=3)
               if 1 <= sum(abs(x) for x in k) <= 4]) == 128, "128 k vectors count")
    check("84 monomials" in src and "165 monomials" in src, "monomial counts in text")
    check("35 monomials" in src, "planar 35 monomial count in text")
    check(comb(6 + 3, 3) == 84 and comb(8 + 3, 3) == 165 and comb(4 + 3, 3) == 35,
          "monomial combinatorial counts")
    check("& 40 & 128" in src, "planar/spatial non-resonance counts (40/128) in tab:barrier")
    check("9 variables" in src and "17 variables" in src,
          "extended-field variable counts in text")
    check(len([k for k in __import__("itertools").product(range(-4, 5), repeat=2)
               if 1 <= sum(abs(x) for x in k) <= 4]) == 40, "40 planar k vectors count")
    for lab in ("prop:screen", "prop:margins", "prop:tol", "tab:barrier", "tab:prior", "tab:excl"):
        check(f"\\label{{{lab}}}" in src, f"missing label {lab}")


def comb(n, k):
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


# ---------------------------------------------------------------------------
# 5. PDF checks
# ---------------------------------------------------------------------------

def normalize_text(s: str):
    s = s.replace("\u2212", "-").replace("\u2013", "-").replace("\u00d7", "x")
    s = s.replace("\u00a0", " ").replace("\u2009", " ").replace("\u202f", " ")
    return s


def cell_tokens(cell: str):
    """numeric tokens of a LaTeX table cell in the form they take in the PDF text."""
    s = cell.replace("$", "").replace("\\,", "").replace("\\ ", "")
    s = s.replace("{,}", "")
    s = s.replace("\\times", "x").replace("10^{", "10").replace("^{", "")
    s = s.replace("{", "").replace("}", "").replace("\\", " ")
    s = s.replace("\u2212", "-")
    toks = re.findall(r"-?\d+(?:\.\d+)?x10-?\d+|10-?\d+|-?\d+(?:\.\d+)?", s)
    return [t for t in toks if t not in ("-",)]


def check_pdf(S):
    doc = fitz.open(str(PDF))
    pages = doc.page_count
    all_text = "\n".join(doc[i].get_text() for i in range(pages))
    norm = re.sub(r"\s+", "", normalize_text(all_text))

    page1 = normalize_text(doc[0].get_text())
    m = re.search(r"Abstract\s*(.*?)\s*Keywords:", page1, re.S)
    abstract_pdf = m.group(1) if m else ""
    pdf_words = len(abstract_pdf.split())
    src = (PKG / "main.tex").read_text()
    am = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", src, re.S)
    abs_tex = am.group(1) if am else ""
    t = re.sub(r"(?<!\\)%.*", "", abs_tex)
    t = re.sub(r"\\[a-zA-Z]+\*?", " ", t)
    t = re.sub(r"[{}$\\]", " ", t)
    tex_words = len([w for w in t.split() if re.search(r"[A-Za-z0-9]", w)])
    check(150 <= pdf_words <= 250, f"abstract pdf words {pdf_words} outside 150-250")
    check(150 <= tex_words <= 250, f"abstract tex words {tex_words} outside 150-250")

    n_tables = len(re.findall(r"Table \d+:", all_text))
    n_inputs = len(re.findall(r"\\input\{tables/tab", src))
    n_captions = len(re.findall(r"\\caption\{", src))
    check(n_inputs == 12, f"main.tex inputs {n_inputs} table fragments, expected 12")
    check(n_captions == 14, f"main.tex captions {n_captions}, expected 14")
    check(n_tables == n_captions, f"PDF table captions {n_tables} != main.tex captions {n_captions}")
    check("??" not in all_text, "PDF contains unresolved references '??'")
    for prop in ("Proposition 4", "Proposition 5", "Proposition 6"):
        check(prop in all_text, f"PDF missing {prop}")
    for tok in ("2,135,594", "22,599", "35 monomials", "9 variables", "17 variables",
                "10 orbits"):
        check(tok.replace(" ", "") in norm.replace(" ", ""),
              f"PDF missing static table token '{tok}'")

    missing = []
    cells_total = 0
    fragments = sorted(TABLES.glob("tab_*.tex"))
    check(len(fragments) == 12, f"fragment files {len(fragments)}")
    for fp in fragments:
        rows = split_rows(fp.read_text())
        for ri, r in enumerate(rows):
            for ci, cell in enumerate(r):
                if not re.search(r"\d", cell):
                    continue
                cells_total += 1
                if "{,}" in cell:
                    tok = re.sub(r"[$\\{}]", "", cell).replace("\\,", "").replace(" ", "")
                    tok = tok.replace("\\", "")
                    if tok not in norm:
                        missing.append((fp.name, ri + 1, ci + 1, tok))
                    continue
                for tok in cell_tokens(cell):
                    if tok and tok not in norm:
                        missing.append((fp.name, ri + 1, ci + 1, tok))
    check(len(missing) == 0, f"PDF text missing {len(missing)} numeric tokens: {missing[:8]}")

    # log check
    log_txt = LOG.read_text() if LOG.exists() else ""
    bad = [ln for ln in log_txt.splitlines()
           if ("Overfull" in ln or "Underfull" in ln or "Warning" in ln
               or ln.startswith("!"))]
    check(not bad, f"main.log has {len(bad)} warning/overfull/error lines: {bad[:4]}")
    mw = re.search(r"Output written on main\.(?:pdf|xdv) \((\d+) pages", log_txt)
    check(bool(mw) and int(mw.group(1)) == pages, "log page count != pdf page count")

    # bibliography completeness: every \cite key is in references.bib
    bib = (PKG / "references.bib").read_text()
    bibkeys = set(re.findall(r"@\w+\{([^,\s]+),", bib))
    citkeys = set()
    for grp in re.findall(r"\\cite[a-z]*\{([^}]*)\}", src):
        for k in grp.split(","):
            citkeys.add(k.strip())
    check(citkeys <= bibkeys, f"cite keys missing in references.bib: {sorted(citkeys - bibkeys)}")

    return {
        "pdf_pages": pages,
        "pdf_tables_captioned": n_tables,
        "table_fragments": len(fragments),
        "abstract_words_tex_source": tex_words,
        "abstract_words_pdf": pdf_words,
        "table_cells_checked_in_pdf": cells_total,
        "table_cells_missing_in_pdf": len(missing),
        "log_bad_lines": len(bad),
        "pdf_bytes": PDF.stat().st_size,
    }


def main():
    S = load_all()
    check_sources(S)
    check_new_orbits(S)
    check_extended(S)
    check_tables(S)
    check_macros(S)
    pdfrep = check_pdf(S)
    report = {
        "status": "PASS" if not FAILS else "FAIL",
        "checks_run": CHECKS["n"],
        "failures": FAILS,
        "certified_orbits": len(S["certs"]),
        "pending": S["pending"],
        "candidates": len(S["cands"]),
        **pdfrep,
    }
    (PKG / "data" / "verification_report.json").write_text(
        json.dumps(report, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    lines = [f"status: {report['status']}",
             f"checks run: {report['checks_run']}",
             f"failures: {len(FAILS)}"]
    for f in FAILS[:60]:
        lines.append("  FAIL: " + f)
    for k, v in report.items():
        if k not in ("status", "checks_run", "failures"):
            lines.append(f"{k}: {v}")
    (PKG / "data" / "verification_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    raise SystemExit(0 if not FAILS else 1)


if __name__ == "__main__":
    main()
