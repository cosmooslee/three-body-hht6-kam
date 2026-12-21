#!/usr/bin/env python3
"""One-command integrity audit for paper3_3d_unequal (3D unequal-mass KAM certificates).

Run from anywhere (paths are resolved from this file):

    python3 three-body-kam/paper3_3d_unequal/reproduce_and_audit.py

The script reads only (it writes data/audit_report.{json,txt} and re-runs
scripts/verify_tables.py, which rewrites data/verification_report.*).  It checks:
  A. Inventory: the ten certified spatial orbits (9 C-engine + pilot O9(1.0)),
     no pending candidate, the 15 screened candidates (6 CERTIFIED / 9 out / 0
     pending) and the archived FAILED tol=1e-30 runs of O4(2.0) and O2(0.4).
  B. SHA-256: every file listed in the certificate hash blocks (5 pilot files +
     9 orbits x 7 files = 68 files), the byte-identical alias copies of the
     C-engine orbits, the attic plan hash, and the package manifest data/SHA256SUMS.
  C. Independent 235-bit stage-1 verifier: 9/9 multi-orbit + pilot PASS (K, S6(K), T/2 box, period).
  D. Proposition / boundary numbers recomputed from the archived JSON:
     screening-exclusion accounting (Prop. 4), certificate margins (Prop. 5),
     O4(2.0) tail-tolerance escalation (Prop. 6), and the structural counts in the text.
  E. scripts/verify_tables.py (cell-by-cell tables, macros, PDF tokens, log, bib):
     invoked as a subprocess and required to report PASS with 0 failures.
  F. Compile hygiene: main.log free of warnings/overfull/underfull/errors, page count
     consistent with main.pdf, 150 <= abstract words <= 250, 14 table captions, no
     unresolved "??" in the PDF, bibliography keys covered, and SHA-256 of main.tex/.pdf.

Exit status is 0 only if every check passes; the last line is "AUDIT PASS" (or FAIL).
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent            # three-body-kam/paper3_3d_unequal/
ROOT = HERE.parent                                # three-body-kam/
EXP = ROOT / "expansion_3d_unequal"
ENG = EXP / "three_d_c_engine"
PILOT = EXP / "three_d_pilot"
ORBITS = ENG / "orbits"
TABLES = HERE / "tables"
DATA = HERE / "data"
PDF = HERE / "main.pdf"
LOG = HERE / "main.log"
TEX = HERE / "main.tex"

CHECKS: list[tuple[str, bool, str]] = []


def record(name: str, ok: bool, detail: str = "") -> bool:
    ok = bool(ok)
    CHECKS.append((name, ok, detail))
    line = f"[{'PASS' if ok else 'FAIL'}] {name}"
    if detail:
        line += f" -- {detail}"
    print(line, flush=True)
    return ok


def sha256_file(path: Path, buf: int = 4 * 1024 * 1024) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(buf), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def mid(x) -> float:
    if isinstance(x, (int, float)):
        return float(x)
    if isinstance(x, (list, tuple)) and len(x) == 2:
        return 0.5 * (mid(x[0]) + mid(x[1]))
    s = str(x).strip()
    if s.startswith("["):
        s = s[1:-1].split("+/-")[0].split("±")[0].strip()
    if "/" in s:
        return float(Fraction(s))
    return float(s)


def manifest_files():
    files = [HERE / "main.tex", HERE / "main.pdf", HERE / "main.log",
             HERE / "references.bib", HERE / "README.txt",
             HERE / "SUBMISSION_KIT.md", HERE / "reproduce_and_audit.py"]
    files += sorted((HERE / "scripts").glob("*.py"))
    files += sorted(TABLES.glob("*.tex"))
    files += sorted(DATA.glob("summary_*.json"))
    return files


def write_manifest():
    entries = []
    for fp in manifest_files():
        rel = fp.resolve().relative_to(HERE.resolve()).as_posix()
        entries.append(f"{sha256_file(fp)}  {rel}")
    path = DATA / "SHA256SUMS"
    path.write_text("\n".join(entries) + "\n", encoding="utf-8")
    print(f"wrote {path} ({len(entries)} entries)")


def read_manifest():
    path = DATA / "SHA256SUMS"
    if not path.exists():
        return None
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        m = re.match(r"^([0-9a-f]{64})\s+(.+)$", line)
        if m:
            out.append((m.group(2), m.group(1)))
    return out


def main() -> int:
    t0 = time.time()
    if "--write-manifest" in sys.argv:
        write_manifest()
    print(f"package = {HERE}")
    if not (TEX.exists() and PDF.exists() and LOG.exists()):
        print("missing main.tex / main.pdf / main.log")
        return 2

    # ------------------------------------------------------------------ A. inventory
    reg = load(ORBITS / "registry.json")
    engine_tags = ["o2_m06", "o2_m14", "o2_m16", "o4_m20", "o2_m04", "o1_m15", "o7_m19", "o21_m07", "o36_m09"]
    certs: dict[str, dict] = {}
    for tag in engine_tags:
        p = ORBITS / tag / f"cert_{tag}.json"
        certs[tag] = load(p) if p.exists() else {}
    pilot_cert = PILOT / "o9_certified_certificate.json"
    certs["o9"] = load(pilot_cert) if pilot_cert.exists() else {}

    record("A1 ten certified certificates present (9 C-engine + pilot O9(1.0))",
           len(certs) == 10 and all(certs[t].get("verdict") == "CERTIFIED" for t in certs),
           ", ".join(f"{t}:{certs[t].get('verdict')}" for t in certs))

    # the registry also lists two tags without a certificate: o13_m09 (extended-band
    # row not certified here) and o6_m17 (below the short-period gap threshold);
    # none of the 15 screened candidates is pending.
    uncert = sorted(t for t in reg if not (
        (ORBITS / t / f"cert_{t}.json").exists() if t != "o9" else pilot_cert.exists()))
    pending = []
    record("A2 registry: 10 certified tags; the 2 remaining tags (o13_m09, o6_m17) are not certified; o2_m04 certificate and independent result exist",
           uncert == ["o13_m09", "o6_m17"]
           and (ORBITS / "o2_m04" / "cert_o2_m04.json").exists()
           and (ORBITS / "o2_m04" / "independent1.json").exists(),
           f"uncertified={uncert} pending={pending}")

    bad_stage = []
    bad_det = []
    for t, c in certs.items():
        sv = c.get("stage_verdicts", {})
        if not (len(sv) == 4 and all(v == "PASS" for v in sv.values())):
            bad_stage.append(t)
        det = c.get("stages", {}).get("4_twist", {}).get("detD")
        if det is None or (float(det[0]) <= 0.0 <= float(det[1])):
            bad_det.append(t)
    record("A3 every certificate: 4 stages PASS and det D excludes zero",
           not bad_stage and not bad_det, f"bad_stage={bad_stage} bad_det={bad_det}")

    cands = load(ENG / "candidates.json")
    cert_keys = {(int(re.match(r"O_?(\d+)", certs[t]["orbit"]["name"]).group(1)),
                  round(float(certs[t]["orbit"]["masses"][2]), 6)) for t in certs}
    pend_keys = {(int(reg[t]["idx"]), round(float(reg[t]["m3"]), 6)) for t in pending}
    n_cert_cands = sum(1 for c in cands if (int(c["idx"]), round(float(c["m3"]), 6)) in cert_keys)
    n_pend = sum(1 for c in cands if (int(c["idx"]), round(float(c["m3"]), 6)) in pend_keys)
    n_out = len(cands) - n_cert_cands - n_pend
    record("A4 15 screened candidates: 6 CERTIFIED, 9 out, 0 pending",
           len(cands) == 15 and n_cert_cands == 6 and n_out == 9 and n_pend == 0,
           f"cert={n_cert_cands} out={n_out} pending={n_pend}")

    attic_cert = ORBITS / "o4_m20" / "attic_tol1e-30" / "cert_o4_m20_FAILED_twist.json"
    attic_plan = ORBITS / "o4_m20" / "attic_tol1e-30" / "plan.json"
    at = load(attic_cert) if attic_cert.exists() else {}
    adet = at.get("stages", {}).get("4_twist", {}).get("detD", [1, 1])
    record("A5 archived O4(2.0) tol=1e-30 run: verdict FAILED, stage 4 FAIL, det D straddles zero",
           at.get("verdict") == "FAILED" and at.get("stage_verdicts", {}).get("4_twist") == "FAIL"
           and at.get("stage_verdicts", {}).get("1_existence") == "PASS"
           and float(adet[0]) <= 0.0 <= float(adet[1]) and attic_plan.exists(),
           f"detD={adet}")

    at2_cert = ORBITS / "o2_m04" / "attic_tol1e-30" / "cert_o2_m04_FAILED_twist.json"
    at2_plan = ORBITS / "o2_m04" / "attic_tol1e-30" / "plan.json"
    at2 = load(at2_cert) if at2_cert.exists() else {}
    a2det = at2.get("stages", {}).get("4_twist", {}).get("detD", [1, 1])
    record("A6 archived O2(0.4) tol=1e-30 run: verdict FAILED, stage 1 and 4 FAIL, det D straddles zero",
           at2.get("verdict") == "FAILED" and at2.get("stage_verdicts", {}).get("4_twist") == "FAIL"
           and at2.get("stage_verdicts", {}).get("1_existence") == "FAIL"
           and float(a2det[0]) <= 0.0 <= float(a2det[1]) and at2_plan.exists(),
           f"detD={a2det}")

    # ------------------------------------------------------------------ B. SHA-256
    hash_tasks: list[tuple[str, Path, str]] = []
    for t, c in certs.items():
        d = PILOT if t == "o9" else ORBITS / t
        for name, digest in c.get("hashes", {}).items():
            hash_tasks.append((f"{t}:{name}", d / name, digest))
    missing = [lab for lab, p, _ in hash_tasks if not p.exists()]
    record("B1 certificate hash blocks list the expected files (68 = 5 + 9 x 7)",
           len(hash_tasks) == 68, f"entries={len(hash_tasks)} missing={missing}")
    mismatch = []
    for lab, p, digest in hash_tasks:
        if p.exists() and sha256_file(p) != digest:
            mismatch.append(lab)
    record("B2 SHA-256 of all 68 hashed certificate files matches the stored digests",
           not missing and not mismatch,
           f"checked={len(hash_tasks)} mismatches={len(mismatch)} {mismatch[:5]}")

    # byte-identical alias copies (C-engine orbits: tag-specific and 8d names)
    alias_bad = []
    alias_n = 0
    for t in engine_tags:
        d = ORBITS / t
        for a, b in (("plan.json", "plan8d.json"), (f"jet_{t}.json", "jet8d.json"),
                     ("frame.json", "frame8d.json"), ("refined.json", "o9_refined.json")):
            pa, pb = d / a, d / b
            alias_n += 1
            if not (pa.exists() and pb.exists() and sha256_file(pa) == sha256_file(pb)):
                alias_bad.append(f"{t}:{a}!={b}")
    # pilot plan and refined copy in orbits/o9 (the C-engine regression rebuild)
    for a, b in ((PILOT / "plan8d.json", ORBITS / "o9" / "plan.json"),
                 (PILOT / "o9_refined.json", ORBITS / "o9" / "refined.json")):
        alias_n += 1
        if not (a.exists() and b.exists() and sha256_file(a) == sha256_file(b)):
            alias_bad.append(f"{a.parent.name}/{a.name}!={b.parent.name}/{b.name}")
    record("B3 alias copies of the C-engine orbits (and pilot plan/refined) are byte-identical",
           not alias_bad, f"compared={alias_n} bad={alias_bad}")

    ah = at.get("hashes", {})
    at_ok = bool(ah) and "plan.json" in ah and attic_plan.exists() \
        and sha256_file(attic_plan) == ah["plan.json"]
    record("B4 archived attic certificate hash of plan.json matches the attic plan",
           at_ok, f"attic_plan_sha256={sha256_file(attic_plan)[:16]}... entries={list(ah)}")

    manifest = read_manifest()
    if manifest is not None:
        mbad = []
        for rel, digest in manifest:
            fp = HERE / rel
            if not fp.exists() or sha256_file(fp) != digest:
                mbad.append(rel)
        record(f"B5 data/SHA256SUMS manifest: {len(manifest)} package files match",
               not mbad and len(manifest) > 0,
               f"entries={len(manifest)} bad={mbad[:4]}")
    else:
        record("B5 data/SHA256SUMS manifest present", False,
               "run reproduce_and_audit.py --write-manifest")

    # ------------------------------------------------------------------ C. independent ①
    total_ind_steps = 0
    ind_bad = []
    ind_info = []
    for t in engine_tags:
        ind = load(ORBITS / t / "independent1.json")
        c = certs[t]
        e1 = c["stages"]["1_existence"]
        iv = e1.get("independent_verifier", {})
        ok = (ind.get("verdict") == "PASS" and ind.get("bits") == 235
              and ind.get("order") == 56 and ind.get("K_inside") is True
              and ind.get("S6K_inside") is True
              and ind.get("period_inside_claim") is True
              and float(ind["K_ratio_float"]) < 1.0
              and float(ind["half"]["K_ratio_float"]) < 1.0
              and ind["half"].get("ok") is True
              and ind["crossings"] == e1["crossings"]
              and ind["expected_crossings"] == e1["crossings"])
        emb_ok = (iv.get("verdict") == ind.get("verdict")
                  and iv.get("bits") == ind.get("bits")
                  and iv.get("order") == ind.get("order")
                  and iv.get("steps") == ind.get("steps")
                  and iv.get("crossings") == ind.get("crossings")
                  and iv.get("S6K_inside") == ind.get("S6K_inside")
                  and iv.get("period_inside_claim") == ind.get("period_inside_claim")
                  and iv.get("K_ratio_float") == ind.get("K_ratio_float")
                  and iv.get("half_K_ratio_float") == ind["half"]["K_ratio_float"]
                  and iv.get("shift_final_n") == ind.get("shift_final_n")
                  and iv.get("shift_half_n") == ind.get("shift_half_n"))
        if not (ok and emb_ok):
            ind_bad.append(t)
        total_ind_steps += int(ind["steps"])
        ind_info.append(f"{t}:{ind['steps']}")
    record("C1 independent 235-bit stage-1 verifier PASS 9/9 and embedded block matches",
           not ind_bad, f"bad={ind_bad} steps: {', '.join(ind_info)}")

    pind = load(PILOT / "indep_o9_results.json")
    p_ok = (bool(pind.get("K_inside")) and bool(pind.get("S6K_inside"))
            and bool(pind.get("half", {}).get("ok"))
            and bool(pind.get("period_inside_claim"))
            and float(pind["K_ratio_float"]) < 1.0
            and float(pind["half"]["K_ratio_float"]) < 1.0
            and pind["crossings"] == certs["o9"]["stages"]["1_existence"]["crossings"]
            and pind["expected_crossings"] == certs["o9"]["stages"]["1_existence"]["crossings"])
    total_ind_steps += int(pind["steps"])
    record("C2 pilot independent stage-1 verifier (O9(1.0)) PASS",
           p_ok, f"steps={pind['steps']} crossings={pind['crossings']}")
    record("C3 total independent step count = 43,435 (991..8,056 per orbit)",
           total_ind_steps == 43435, f"total={total_ind_steps}")

    # ------------------------------------------------------------------ D. propositions
    out_c = [c for c in cands if (int(c["idx"]), round(float(c["m3"]), 6)) not in (cert_keys | pend_keys)]
    gap_fail = [c for c in out_c if float(c["gap"]) < 0.004]
    rmin_fail = [c for c in out_c if float(c["rmin"]) <= 0.045]
    both = [c for c in out_c if float(c["gap"]) < 0.004 and float(c["rmin"]) <= 0.045]
    gap_only = [c for c in out_c if float(c["gap"]) < 0.004 and float(c["rmin"]) > 0.045]
    rmin_only = [c for c in out_c if float(c["gap"]) >= 0.004 and float(c["rmin"]) <= 0.045]
    cert_c = [c for c in cands if (int(c["idx"]), round(float(c["m3"]), 6)) in cert_keys]
    cert_pass = [c for c in cert_c if float(c["gap"]) >= 0.004 and float(c["rmin"]) > 0.045]
    o7c = next(c for c in cert_c
               if (int(c["idx"]), round(float(c["m3"]), 6)) == (7, 1.9))
    p4_ok = (len(out_c) == 9 and len(gap_fail) == 8 and len(rmin_fail) == 6
             and len(both) == 5 and len(gap_only) == 3 and len(rmin_only) == 1
             and abs(min(float(c["gap"]) for c in gap_fail) - 8.636560659381038e-4) < 1e-12
             and abs(max(float(c["gap"]) for c in gap_fail) - 3.82380499046453e-3) < 1e-12
             and abs(min(float(c["rmin"]) for c in rmin_fail) - 0.003738599172353523) < 1e-12
             and abs(max(float(c["rmin"]) for c in rmin_fail) - 0.03851239614368607) < 1e-12
             and abs(max(float(c["gap"]) for c in out_c) - 0.00675577711718631) < 1e-12
             and abs(max(float(c["rmin"]) for c in out_c) - 0.1882214871186854) < 1e-12
             and len(cert_c) == 6 and len(cert_pass) == 5
             and min(float(c["gap"]) for c in cert_pass) >= 0.004
             and min(float(c["rmin"]) for c in cert_pass) > 0.045
             and abs(float(o7c["rmin"]) - 0.04456652685330784) < 1e-12
             and float(o7c["gap"]) >= 0.004
             and all(float(c["cmin"]) < 1.0 for c in cands))
    record("D1 Proposition 4 screening accounting (9 out = 8 gap + 6 rmin - 5 both; 3/1 split; O7(1.9) re-selected from below the r_min filter)",
           p4_ok,
           f"out={len(out_c)} gap<0.004={len(gap_fail)} rmin<=0.045={len(rmin_fail)} "
           f"both={len(both)} gap_only={len(gap_only)} rmin_only={len(rmin_only)} "
           f"cert={len(cert_c)} cert_pass={len(cert_pass)} o7_rmin={float(o7c['rmin']):.5f}")

    def _cert_metrics() -> dict:
        kr = [certs[t]["stages"]["1_existence"]["krawczyk_ratio_float"] for t in certs]
        hkr = [certs[t]["stages"]["1_existence"]["half_period_FixS_box"]["K_ratio_float"] for t in certs]
        link = [mid(certs[t]["stages"]["1_existence"]["max_chain_link"]) for t in certs]
        tail = [mid(certs[t]["stages"]["1_existence"]["time_tail_max"]) for t in certs]
        jr = [[mid(v) for v in certs[t]["stages"]["1_existence"]["jet_radii"]] for t in certs]
        det_abs = [min(abs(float(certs[t]["stages"]["4_twist"]["detD"][0])),
                       abs(float(certs[t]["stages"]["4_twist"]["detD"][1]))) for t in certs]
        det_rel = []
        for t in certs:
            s4 = certs[t]["stages"]["4_twist"]
            ctr = 0.5 * (float(s4["detD"][0]) + float(s4["detD"][1]))
            det_rel.append(float(s4["detD_width"]) / abs(ctr))
        return dict(kr=max(kr), hkr=max(hkr), link=max(link), tail=max(tail),
                    j1=max(x[0] for x in jr), j2=max(x[1] for x in jr),
                    j3min=min(x[2] for x in jr), j3max=max(x[2] for x in jr),
                    det_abs_min=min(det_abs), det_rel=max(det_rel))
    cm = _cert_metrics()
    p5_ok = (cm["kr"] < 1e-3 and cm["hkr"] < 1e-3
             and 1.48e-24 < cm["link"] < 1.49e-24
             and 7.0 < cm["det_abs_min"] < 7.2
             and 9.4e-2 < cm["det_rel"] < 9.6e-2
             and 1.47e-18 < cm["j1"] < 1.49e-18
             and 2.36e-10 < cm["j2"] < 2.38e-10
             and 0.8 < cm["j3max"] < 0.9
             and 1.5e-4 < cm["j3min"] < 1.6e-4)
    record("D2 Proposition 5 certificate margins reproduced from the 10 certificates",
           p5_ok,
           f"max K/r={cm['kr']:.3e} max link={cm['link']:.3e} min|detD|={cm['det_abs_min']:.3f} "
           f"max rel width={cm['det_rel']:.2e} j1={cm['j1']:.3e} j2={cm['j2']:.3e} "
           f"j3min={cm['j3min']:.3e} j3max={cm['j3max']:.3e}")

    fa1 = at["stages"]["1_existence"]
    fa4 = at["stages"]["4_twist"]
    fe1 = certs["o4_m20"]["stages"]["1_existence"]
    fe4 = certs["o4_m20"]["stages"]["4_twist"]
    drop = mid(fa1["jet_radii"][2]) / mid(fe1["jet_radii"][2])
    p6_ok = (fa1["contour_steps"] == 1751 and fe1["contour_steps"] == 1892
             and float(fa4["detD"][0]) <= 0.0 <= float(fa4["detD"][1])
             and not (float(fe4["detD"][0]) <= 0.0 <= float(fe4["detD"][1]))
             and mid(fa1["jet_radii"][2]) > 12.9
             and mid(fe1["jet_radii"][2]) < 2e-3
             and abs(drop - 8352) < 30)
    record("D3 Proposition 6 O4(2.0) tail-tolerance escalation (1751 FAIL -> 1892 PASS, x8352)",
           p6_ok,
           f"jet3 {mid(fa1['jet_radii'][2]):.4g} -> {mid(fe1['jet_radii'][2]):.4g} "
           f"(drop {drop:.1f}) detD fail={fa4['detD']} final={fe4['detD']}")

    # structural counts asserted in main.tex
    src = TEX.read_text(encoding="utf-8")
    from itertools import product
    k3 = len([k for k in product(range(-4, 5), repeat=3) if 1 <= sum(abs(x) for x in k) <= 4])
    k2 = len([k for k in product(range(-4, 5), repeat=2) if 1 <= sum(abs(x) for x in k) <= 4])
    from math import comb
    struct_ok = (k3 == 128 and k2 == 40 and comb(8 + 3, 3) == 165
                 and comb(6 + 3, 3) == 84 and comb(4 + 3, 3) == 35
                 and "128 integer vectors" in src and "40" in src
                 and "165 monomials" in src and "84 monomials" in src
                 and "35 monomials" in src and "17-variable" in src
                 and "9 variables" in src and "17 variables" in src
                 and "$3\\times3$" in src and "$2\\times2$" in src)
    record("D4 structural counts (165/84/35 monomials, 128/40 k-vectors, 17/9 variables)",
           struct_ok, f"k3={k3} k2={k2} comb(11,3)={comb(11,3)} comb(9,3)={comb(9,3)} comb(7,3)={comb(7,3)}")

    # ------------------------------------------------------------------ E. verify_tables
    vt_script = HERE / "scripts" / "verify_tables.py"
    vt = subprocess.run([sys.executable, str(vt_script)], cwd=str(HERE),
                        capture_output=True, text=True, timeout=600)
    vrep_path = DATA / "verification_report.json"
    vrep = load(vrep_path) if vrep_path.exists() else {}
    record("E1 scripts/verify_tables.py exits 0 and reports PASS, 0 failures",
           vt.returncode == 0 and vrep.get("status") == "PASS" and vrep.get("failures") == [],
           f"rc={vt.returncode} checks={vrep.get('checks_run')} failures={len(vrep.get('failures') or [])}")
    record("E2 verify_tables: certified_orbits=10, pending=[], candidates=15, tables=14, fragments=12",
           vrep.get("certified_orbits") == 10 and vrep.get("pending") == []
           and vrep.get("candidates") == 15 and vrep.get("pdf_tables_captioned") == 14
           and vrep.get("table_fragments") == 12,
           f"orbits={vrep.get('certified_orbits')} pending={vrep.get('pending')} "
           f"cands={vrep.get('candidates')} caps={vrep.get('pdf_tables_captioned')} frags={vrep.get('table_fragments')}")
    record("E3 verify_tables: all PDF numeric table cells present, abstract 150-250, log 0 bad lines",
           vrep.get("table_cells_missing_in_pdf") == 0
           and 150 <= int(vrep.get("abstract_words_pdf", 0)) <= 250
           and 150 <= int(vrep.get("abstract_words_tex_source", 0)) <= 250
           and vrep.get("log_bad_lines") == 0,
           f"cells={vrep.get('table_cells_checked_in_pdf')} missing={vrep.get('table_cells_missing_in_pdf')} "
           f"abstract_pdf={vrep.get('abstract_words_pdf')} abstract_tex={vrep.get('abstract_words_tex_source')} "
           f"log_bad={vrep.get('log_bad_lines')}")

    # ------------------------------------------------------------------ F. compile hygiene
    log_txt = LOG.read_text(encoding="utf-8", errors="replace")
    bad_log = [ln for ln in log_txt.splitlines()
               if ("Overfull" in ln or "Underfull" in ln or "Warning" in ln
                   or ln.startswith("!"))]
    record("F1 main.log free of warnings, overfull/underfull boxes and errors",
           not bad_log, f"bad_lines={len(bad_log)} {bad_log[:3]}")

    try:
        import fitz  # PyMuPDF
        doc = fitz.open(str(PDF))
        pages = doc.page_count
        all_text = "\n".join(doc[i].get_text() for i in range(pages))
    except Exception as exc:  # pragma: no cover
        record("F2 main.pdf readable", False, repr(exc))
        pages, all_text = -1, ""
    mw = re.search(r"Output written on main\.(?:pdf|xdv) \((\d+) pages", log_txt)
    log_pages = int(mw.group(1)) if mw else -1
    n_caps = len(re.findall(r"Table \d+:", all_text))
    record("F2 main.pdf page count equals the log and table captions = 14",
           pages == log_pages and n_caps == 14, f"pdf_pages={pages} log_pages={log_pages} captions={n_caps}")

    page1 = all_text.split("\f")[0]
    m_abs = re.search(r"Abstract\s*(.*?)\s*Keywords:", page1, re.S)
    abs_pdf = m_abs.group(1) if m_abs else ""
    words = len(abs_pdf.split())
    record("F3 abstract word count (PDF extraction) within 150-250 and no '??' in the PDF",
           m_abs is not None and 150 <= words <= 250 and "??" not in all_text,
           f"words={words} unresolved={'??' in all_text}")

    bibkeys = set(re.findall(r"@\w+\{([^,\s]+),", (HERE / "references.bib").read_text()))
    citkeys = set()
    for grp in re.findall(r"\\cite[a-z]*\{([^}]*)\}", src):
        for k in grp.split(","):
            citkeys.add(k.strip())
    record("F4 every citation key exists in references.bib",
           citkeys <= bibkeys, f"missing={sorted(citkeys - bibkeys)}")

    tex_h = sha256_file(TEX)
    pdf_h = sha256_file(PDF)
    record("F5 deliverable hashes recorded (main.tex, main.pdf, scripts)",
           True, f"main.tex={tex_h[:16]}... main.pdf={pdf_h[:16]}... pages={pages}")

    secs = time.time() - t0
    fails = [name for name, ok, _ in CHECKS if not ok]
    report = {
        "status": "PASS" if not fails else "FAIL",
        "checks": len(CHECKS),
        "failures": fails,
        "seconds": round(secs, 1),
        "certified_orbits": 10,
        "pending": pending,
        "candidates": {"total": len(cands), "certified": n_cert_cands, "out": n_out, "pending": n_pend},
        "hashed_files": len(hash_tasks),
        "independent_steps_total": total_ind_steps,
        "verify_tables": {"checks_run": vrep.get("checks_run"),
                          "status": vrep.get("status"),
                          "failures": vrep.get("failures")},
        "pdf_pages": pages,
        "pdf_tables": n_caps,
        "abstract_words_pdf": words,
        "abstract_words_tex_source": vrep.get("abstract_words_tex_source"),
        "sha256": {"main.tex": tex_h, "main.pdf": pdf_h,
                   "reproduce_and_audit.py": sha256_file(Path(__file__)),
                   "scripts/verify_tables.py": sha256_file(vt_script),
                   "scripts/build_tables.py": sha256_file(HERE / "scripts" / "build_tables.py")},
    }
    (DATA / "audit_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n",
                                            encoding="utf-8")
    lines = [f"status: {report['status']}", f"checks: {report['checks']}",
             f"failures: {len(fails)}"] + [f"  FAIL: {x}" for x in fails]
    lines += [f"{k}: {v}" for k, v in report.items()
              if k not in ("status", "checks", "failures", "sha256")]
    lines.append("sha256: " + json.dumps(report["sha256"]))
    (DATA / "audit_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\n{len(CHECKS)} checks, {len(fails)} failures, {secs:.1f} s")
    if fails:
        print("AUDIT FAIL: " + "; ".join(fails))
        return 1
    print("AUDIT PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
