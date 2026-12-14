"""Screen the HHT 971-orbit catalogue for batch-certification candidates.

Input : `data/ics_971_100.txt` (971 rows, columns vx vy T T*, 100 digits),
        `out/survey_*.json` (float 1-period survey: r_min, syzygy count, region,
        partner, closure).
Output: ranked candidate list as JSON.  NOTE (2026-12-14): this is the 55-row
screener of batch 1; `batch/screen_all.py` + `batch/merge_screening.py` produce the
whole-catalogue `batch_results/screening.json`.  This script now writes
`screening_legacy55.json` so it cannot overwrite that file.

The screening score is the scale-invariant closest approach
`rho = r_min * |E|`, which is the quantity that decides whether a rigorous
interval integration survives (Moth II, the hardest already proven orbit, has
rho = 0.065).  Cost is measured by (a) the real period T, which sets the number
of fixed steps, and (b) the syzygy count, which sets the number of crossings.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "ics_971_100.txt"
PROVEN = {1: "Figure-8 (Kapela-Simo 2017)",
          4: "Moth II (Nguyen 2026)",
          6: "HHT no. 6: certified by this project (2026-12-14)",
          88: "Figure-8 satellite (Nguyen 2026)"}
CONDITIONAL = {2: "Moth I: conditional public KAM computation (GCY, not peer reviewed)"}


def catalogue():
    rows = {}
    for i, line in enumerate(DATA.read_text().splitlines(), 1):
        parts = line.split()
        if len(parts) >= 4:
            rows[i] = parts[:4]
    return rows


def survey():
    out = {}
    for name in ("survey_1_30.json", "survey_31_55.json"):
        p = ROOT / "out" / name
        if p.exists():
            for r in json.loads(p.read_text()):
                out[r["row"]] = r
    return out


def screen():
    cat, srv = catalogue(), survey()
    same = {}
    for n, r in srv.items():
        if r.get("partner"):
            same.setdefault(r["partner"], []).append(n)
    cands = []
    for n, r in sorted(srv.items()):
        if n in PROVEN:
            continue
        if r.get("partner") in PROVEN and r["partner"] != n:
            continue  # same solution as a proven row
        E = abs(r["E"])
        cands.append(
            dict(
                row=n,
                region=r["region"],
                partner=r.get("partner"),
                T=r["T"],
                Tstar=r["Ts"],
                rmin=r["rmin"],
                rho=r["rmin"] * E,
                ncross=r.get("ncross"),
                closure=r.get("closure"),
                conditional=CONDITIONAL.get(n),
                step_estimate=int(r["T"] / 0.0151),
            )
        )
    cands.sort(key=lambda c: -c["rho"])
    return dict(catalogue_rows=len(cat), surveyed=len(srv), candidates=cands)


if __name__ == "__main__":
    d = screen()
    print(f"{d['catalogue_rows']} rows in catalogue, {d['surveyed']} float-surveyed")
    print(f"{'row':>4} {'region':<17} {'T':>8} {'rho':>7} {'ncross':>6} {'steps':>6}  note")
    for c in d["candidates"]:
        note = "conditional public result" if c["conditional"] else ""
        print(
            f"{c['row']:>4} {c['region']:<17} {c['T']:8.2f} {c['rho']:7.4f} "
            f"{str(c['ncross']):>6} {c['step_estimate']:>6}  {note}"
        )
    Path(ROOT / "batch_results" / "screening_legacy55.json").write_text(json.dumps(d, indent=1))
