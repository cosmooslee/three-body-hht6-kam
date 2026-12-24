#!/usr/bin/env python3
"""Aggregate the layer reports of verify_all.sh into one PASS/FAIL table and exit code."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def read_json(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def main():
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", default=str(here / "results"))
    ap.add_argument("--elapsed", type=int, default=0)
    args = ap.parse_args()
    rd = Path(args.results_dir)

    rows = []
    all_ok = True

    # ---- layer 1a: pack-level sha256sum -c
    sums = (here / "SHA256SUMS").read_text().splitlines()
    n_total = sum(1 for line in sums if line.strip())
    check_txt = rd / "sha256_check.txt"
    n_ok = 0
    if check_txt.exists():
        for line in check_txt.read_text().splitlines():
            if line.endswith(": OK"):
                n_ok += 1
    rc_txt = (rd / "sha256_rc.txt").read_text().strip() if (rd / "sha256_rc.txt").exists() else "1"
    ok1a = (rc_txt == "0") and (n_ok == n_total)
    all_ok &= ok1a
    rows.append(("1", f"repro_pack SHA-256 (SHA256SUMS, {n_total} files)", n_total, n_ok,
                 n_total - n_ok, "PASS" if ok1a else "FAIL", ""))

    # ---- layer 1b
    l1b = read_json(rd / "layer1_mirror.json")
    if l1b:
        all_ok &= l1b["status"] == "PASS"
        rows.append(("1", "Zenodo v1.6.0 mirror (sha256+md5+size vs record map)",
                     l1b["checks"], l1b["passed"], l1b["failed"], l1b["status"],
                     f"{l1b.get('seconds', 0)} s"))
    else:
        all_ok = False
        rows.append(("1", "Zenodo v1.6.0 mirror", 0, 0, 0, "MISSING", ""))

    # ---- layer 2
    l2 = read_json(rd / "layer2.json")
    if l2:
        all_ok &= l2["status"] == "PASS"
        for o in l2["orbits"]:
            s = o["summary"]
            rows.append(("2", f"certificate audit — {o['tag']} {s['orbit']} m3={s['m3']}",
                         o["checks"], o["passed"], o["failed"], o["status"], ""))
    else:
        all_ok = False
        rows.append(("2", "certificate audit", 0, 0, 0, "MISSING", ""))

    # ---- layer 3
    l3 = read_json(rd / "layer3.json")
    if l3:
        all_ok &= l3["status"] == "PASS"
        for o in l3["orbits"]:
            s = o["summary"]
            t = f"{s.get('seconds_integration', 0)} s"
            if "seconds_spectrum" in s:
                t += f" + spectrum {s['seconds_spectrum']} s"
            rows.append(("3", f"independent integration — {o['tag']} {s['orbit']} m3={s['m3']}",
                         o["checks"], o["passed"], o["failed"], o["status"], t))
    else:
        all_ok = False
        rows.append(("3", "independent integration", 0, 0, 0, "MISSING", ""))

    tot_c = sum(r[2] for r in rows)
    tot_p = sum(r[3] for r in rows)

    print()
    print("=" * 96)
    print(" CosmoSpace — spatial (3D) three-body KAM certificates v1.6.0 — REPRODUCTION SUMMARY")
    print(" Zenodo DOI 10.5281/zenodo.25607159  ·  https://github.com/cosmooslee/three-body-hht6-kam")
    print("=" * 96)
    print(f" {'L':1}  {'LAYER / ITEM':56}  {'CHECKS':>6}  {'PASS':>5}  {'FAIL':>4}  {'STATUS':6}  TIME")
    print(" " + "-" * 94)
    for l, name, c, p, f, st, t in rows:
        print(f" {l:1}  {name:56}  {c:6d}  {p:5d}  {f:4d}  {st:6}  {t}")
    print(" " + "-" * 94)
    print(f"    {'TOTAL':56}  {tot_c:6d}  {tot_p:5d}  {tot_c - tot_p:4d}  "
          f"{'PASS' if all_ok else 'FAIL':6}  {args.elapsed} s")
    print("=" * 96)

    # highlights from layer 3 (recomputed numbers)
    if l3:
        print(" Independent re-integration highlights (256-bit Taylor, new code — not the producer engine):")
        for o in l3["orbits"]:
            s = o["summary"]
            line = (f"   {o['tag']:7} T={s['T']:.8f}  period residual {s['period_residual']:.2e}"
                    f" · T/2 symmetry {s['symmetry_residual']:.2e}"
                    f" · dH {s['dH']:.1e} · dL {s['dL']:.1e}"
                    f" · interior crossings {s['crossings_sampled']}")
            print(line)
            if "spectrum" in s:
                sp = s["spectrum"]
                print(f"           Floquet alpha recomputed {['%.10f' % a for a in sp['alpha_recomputed']]}")
                print(f"           alpha certificate        {['%.10f' % a for a in sp['alpha_certificate']]}")
                print(f"           max |alpha diff| {max(abs(a - b) for a, b in zip(sp['alpha_recomputed'], sp['alpha_certificate'])):.1e}"
                      f" · |lambda|-1 max {sp['max_abs_multiplier_minus_1']:.1e}"
                      f" · non-resonance gap {sp['nonresonance_gap_recomputed']:.10f}")
        print("=" * 96)
    print(f" OVERALL: {'PASS' if all_ok else 'FAIL'}   ({tot_p}/{tot_c} checks, wall {args.elapsed} s)  exit {0 if all_ok else 1}")
    print("=" * 96)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
