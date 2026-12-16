"""Rebuild `batch_results/BATCH_SUMMARY.json` from the per-orbit certificates.

Reads every `batch_results/HHT_rowNNN.json`, pulls the four stage verdicts and
the numbers the report quotes, and takes region / rho / partner from
`screening.json` (float, all 971 rows) instead of the old 55-row survey.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "batch_results"
BATCH1 = {1, 2, 3, 9, 10, 36, 39, 40}
BATCH2 = {11, 33, 34, 35, 37, 38, 41}
EXTRA2 = {72, 105}
BATCH3 = {212, 309, 308, 160, 161, 546, 240, 162, 163}
BATCH4 = {927, 261, 191, 107, 192}
BATCH5 = {927, 262, 926, 195}
BATCH6 = {4, 8, 13, 16, 196}
BATCH7 = {313, 353, 32, 17}
BATCH8 = {511, 71, 300, 405, 406, 352, 350, 351, 402, 401}
BATCH9 = {68, 67, 125, 126, 124, 123, 200, 199, 194, 193}
BATCH9_RUN = {154, 155, 153, 335, 334}
BATCH10 = {151, 312, 359, 358, 412, 411, 414, 413, 404, 403}
BATCH11 = {7, 54, 91, 349, 348, 324, 323, 426, 321, 510, 508, 507}


def main():
    scr = json.loads((RESULTS / "screening.json").read_text())
    indep = {}
    ip = RESULTS / "INDEPENDENT_CHECK.json"
    if ip.exists():
        indep = {int(k): v for k, v in json.loads(ip.read_text()).get("rows", {}).items()}
    rows = {r["row"]: r for r in scr["rows"]}
    out = []
    for p in sorted(RESULTS.glob("HHT_row*.json")):
        c = json.loads(p.read_text())
        n = c["row"]
        st = c["stages"]
        e, l, t = st["1_existence"], st["2_linear_stability"], st["4_twist"]
        s = rows.get(n, {})
        rec = dict(
            row=n,
            batch=(1 if n in BATCH1 else 2 if n in BATCH2 else "2-extra" if n in EXTRA2
                   else 3 if n in BATCH3 else 5 if n in BATCH5 else 4 if n in BATCH4
                   else 6 if n in BATCH6 else 7 if n in BATCH7 else 8 if n in BATCH8
                   else 9 if n in BATCH9 else "9-run" if n in BATCH9_RUN
                   else 10 if n in BATCH10 else 11 if n in BATCH11 else None),
            verdict=c["verdict"],
            stages=c["stage_verdicts"],
            region=s.get("region"),
            partner=s.get("partner"),
            published_T=c.get("published", {}).get("T"),
            rho=s.get("rho"),
            rmin=s.get("rmin"),
            steps=e.get("contour_steps"),
            crossings=e.get("crossings"),
            radius=e.get("radius"),
            chain_width=e.get("chain_width"),
            krawczyk_ratio=e.get("krawczyk_ratio_upper"),
            s1=l.get("s1"),
            s2=l.get("s2"),
            alpha2=(l.get("alpha") or [None, None])[1],
            min_angle_gap=(st["3_nonresonance"] or {}).get("min_angle_gap"),
            quadratic_divisor_min=(st["3_nonresonance"] or {}).get("quadratic_divisor_min"),
            detD=t.get("detD"),
            symmetry_gap_ok=(t.get("symmetry_gap") is not None),
            uniform_cubic_radius=t.get("uniform_cubic_radius"),
            syzygy=c.get("syzygy", {}).get("word"),
            seconds=(c.get("timings_s") or {}),
            certificate=str(p.relative_to(ROOT)),
            reason=c.get("reason", ""),
        )
        if rec["verdict"] != "CERTIFIED":
            rec["failed_stage"] = c.get("failed_stage")
        if n in indep:
            rec["independent"] = dict(
                stage1=(indep[n].get("stage1") or {}).get("ok"),
                stage4=(indep[n].get("stage4") or {}).get("ok"),
                stage1_crossings=(indep[n].get("stage1") or {}).get("crossings"),
                stage4_checks=(indep[n].get("stage4") or {}).get("checks"),
            )
        out.append(rec)
    out.sort(key=lambda r: (100 if not isinstance(r["batch"], int) else r["batch"], r["row"]))
    certified = [r for r in out if r["verdict"] == "CERTIFIED"]
    new = [r for r in certified if r["row"] not in (1, 4, 88)]
    doc = dict(
        author="Dongkeun Lee",
        updated="2026-12-16",
        batches=[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
        summary=dict(
            total=len(out),
            certified=len(certified),
            failed=len(out) - len(certified),
            distinct_catalogue_orbits_certified=len(new),
            earlier_release=[6],
            distinct_catalogue_orbits_certified_total=len(new) + 1,
        ),
        note=("Row 6 was certified in the release_HHT6 package earlier on 2026-12-14 "
              "and is not repeated in this folder; the total counts it. "
              "`distinct_catalogue_orbits_certified` counts ROWS outside {1, 4, 88}; the "
              "scaled-copy pairs listed in out/BATCH_CERTIFICATION_PROGRESS.md 4.1 reduce those "
              "65 rows to 38 distinct orbits (four new in batch 10: 358/359, 403/404, 411/412, "
              "413/414; five new in batch 11: 348/349, 324, 426, 507, 508). "
              "Batch 9 ran the ten rho-re-ranked rows to four-stage certificates and also ran five "
              "rows of the earlier rho-ranked list (154, 155, 335, 334, 153): four of those close "
              "stages 1-3 and fail the twist, 153 is refused at Krawczyk; they are counted as failures. "
              "Batch 10 ran the ten cheapest rows of the batch-9 recommendation at a chain width of "
              "1e-29: 312, 358, 403, 404, 411, 412, 413 and 414 are certified; 151 and 359 close "
              "stages 1-3 and fail the twist (measured degree-3 jet half-widths 1.6e-4 and 3.55e-7, "
              "and 359 is the scaled copy of certified 358). "
              "Batch 11 (2026-12-16) ran the twelve cheapest rows whose spectral margin is at least "
              "1e-2 (the batch-10 recommendation) at a chain width of 1e-29: 7, 349, 348, 324, 426, 510, 508 and 507 "
              "are certified; 54, 91, 323 and 321 close stages 1-3 and fail the twist because "
              "their det D enclosure (relative width 18.8 for 323, 2.5e7 for 321, and a zero-centred "
              "interval for 54 and 91). The eight certified rows are at 4.4e-9 to 0.103, so the "
              "two groups are separated by two orders of magnitude or more. The margin that ranked the queue does not "
              "predict stage 4: 426 has the smallest margin (0.0246) and passes, while 323 and its "
              "scaled copy 324 share a margin of 0.563 and split (324 certified, 323 failed). "
              "Rows 7 and 510 are scaled copies of the already certified 6 and 511, so batch 11 "
              "adds five distinct orbits (348/349, 324, 426, 507, 508) and the 65 rows outside "
              "{1, 4, 88} reduce to 38 distinct orbits. "
              "Each certificate is a computer-assisted Arb enclosure of four stages "
              "(existence, linear stability, order-4 non-resonance, third-order twist). "
              "No priority claim: rows 1 and 4 reproduce published KAM proofs (Kapela-Simo 2017, Nguyen 2026) and row 88 is prior work."),
        independent=dict(
            source="batch_results/INDEPENDENT_CHECK.json",
            orbits_checked=len(indep),
            stage1_pass=sum(1 for r in indep.values() if (r.get("stage1") or {}).get("ok")),
            stage4_pass=sum(1 for r in indep.values() if (r.get("stage4") or {}).get("ok")),
            both=sum(1 for r in indep.values()
                     if (r.get("stage1") or {}).get("ok") and (r.get("stage4") or {}).get("ok")),
            note=("Counts cover every CERTIFIED orbit including row 6 of the v1.0.0 package. "
                  "A stage-1 refusal is a recorded refusal of the independent Krawczyk test, not a pass: "
                  "see the `stage1_note` in INDEPENDENT_CHECK.json."),
        ),
        orbits=out,
    )
    (RESULTS / "BATCH_SUMMARY.json").write_text(json.dumps(doc, indent=1))
    print(json.dumps(doc["summary"], indent=1))
    for r in out:
        s2 = "-" if not r["s2"] else f"{r['s2'][0]:.10f}"
        dd = "-" if not r["detD"] else f"{r['detD'][0]:.3e}"
        print(f"{r['row']:>4} {str(r['batch']):>8} {r['verdict']:<9} s2={s2} detD={dd} st={r['steps']}")


if __name__ == "__main__":
    main()
