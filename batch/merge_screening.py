"""Merge the tier-1 (971 rows) and tier-2 (389 rows) float screens into
`batch_results/screening.json`, with provenance flags and a candidate pool.

Tier 1 (`screen_all.jsonl`, all 971 rows): one-period float survey of the
reduced 6D flow through the unmodified engine recurrence -> r_min,
rho = r_min*|E|, syzygy count, closure residual, step count.
Tier 2 (`screen_all_twist.jsonl`, every row with rho >= 0.01): the same run
with 6-component dual numbers, i.e. the variational propagation, giving the 4D
section-map linear part L, s1/s2, alpha1/alpha2, the s margins, the 1:-1 Krein
gap, the order<=4 non-resonance gap and the quadratic ("second") division
minimum.

Rows below rho = 0.01 are not twist-screened on purpose: 0.01 is below the
interval-integration survival floor measured in batch 1 (row 3, rho = 0.0154,
loses stage 4 to a degree-three jet inflated by the close encounter), so those
rows cannot be certified whatever their twist is.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "batch_results"

PUBLISHED = {
    1: "Figure-8: KAM proof Kapela-Simo, Nonlinearity 30 (2017) 965",
    4: "Moth II: KAM proof Nguyen, Zenodo 24237402 (2026-11)",
    88: "Figure-8 satellite: KAM proof Nguyen, Zenodo 24517889 (2026-11)",
}
OURS = {2: "batch 1 (implementation check against a conditional public value)",
        6: "HHT no. 6 (2026-12-14)",
        10: "batch 1", 11: "batch 2", 36: "batch 1", 37: "batch 2",
        40: "batch 1", 41: "batch 2", 34: "batch 2", 35: "batch 2",
        72: "batch 2 extra", 105: "batch 2 extra"}
FAILED = {39: "batch 1: s2 margin 3e-10", 9: "batch 1: close-encounter jet",
          3: "batch 1: close encounter + near-parabolic",
          38: "batch 2: s2 margin 1.7e-6", 33: "batch 2: s2 margin 1.6e-4, cubic jet"}
CONDITIONAL = {2: "Moth I: conditional public KAM computation (GCY), not peer reviewed"}

TH = dict(rho_min=0.1, s_margin_min=1e-3, div2_min=1e-3, krein_min=1e-2)


def load(path):
    out = {}
    if Path(path).exists():
        for line in Path(path).read_text().splitlines():
            try:
                r = json.loads(line)
            except Exception:
                continue
            out[r["row"]] = r
    return out


def main():
    t1 = load(RESULTS / "screen_all.jsonl")
    t2 = load(RESULTS / "screen_all_twist.jsonl")
    rows = []
    for n in sorted(t1):
        a = t1[n]
        b = t2.get(n) or {}
        rec = dict(
            row=n, region=a.get("region"), partner=a.get("partner"),
            T=a.get("T"), Tstar=a.get("Tstar"), E=a.get("E"),
            rmin=a.get("rmin"), rho=a.get("rho"), ncross=a.get("ncross"),
            closure=a.get("closure"), steps=a.get("steps"),
            error=a.get("error"),
        )
        if b and "error" not in b:
            for k in ("s1", "s2", "alpha1", "alpha2", "s_margin", "s1_margin",
                      "s2_minus_2", "krein_gap", "nonres_gap", "div2_gap", "div2_gap_mu"):
                rec[k] = b.get(k)
        elif b:
            rec["twist_error"] = b.get("error")
        rec["published"] = PUBLISHED.get(n)
        rec["certified_by_us"] = OURS.get(n)
        rec["failed_batch"] = FAILED.get(n)
        rec["conditional"] = CONDITIONAL.get(n)
        rows.append(rec)

    def viable(r):
        if r["published"] or r["failed_batch"] is not None:
            return False
        if r["certified_by_us"]:
            return False
        if r["partner"] in OURS or r["partner"] in PUBLISHED:
            return False   # same solution as a row we already hold
        if r.get("s_margin") is None:
            return None
        return (r["rho"] >= TH["rho_min"] and r["s_margin"] >= TH["s_margin_min"]
                and r["div2_gap"] >= TH["div2_min"] and r["krein_gap"] >= TH["krein_min"])

    pool, unknown = [], 0
    for r in rows:
        v = viable(r)
        r["viable"] = v
        if v is True and not r["certified_by_us"]:
            pool.append(r)
        if v is None:
            unknown += 1
    pool.sort(key=lambda r: (-min(r["s_margin"], 1.0), r["steps"]))
    rows.sort(key=lambda r: -r["rho"])

    doc = dict(
        author="Dongkeun Lee",
        updated="2026-12-14",
        catalogue_rows=len(t1),
        float_screened=len(t1),
        twist_screened=len(t2),
        method=dict(
            integrator="kam/series.py Series driven by a new float64 level-1 algebra "
                       "(batch/screen_all.py); unmodified engine recurrence",
            model="kam/algebra.py rhs_l1 / hamiltonian_l1, q=(q1,q2,q3), p=(p1,p2,p3)",
            state="(2, 1, 0, vx, -2vx, 2vy)",
            order=dict(tier1="N=14, local eps 1e-10, hmax 0.3"),
            tier2="6-component dual numbers -> variational propagation -> 6D monodromy "
                  "-> 4D q3=0 section linear part L (energy chart, return-time corrected)",
            s_values="A=tr L, B=(A^2-tr L^2)/2, disc=A^2-4(B-2), s=(A-+sqrt(disc))/2 "
                     "(same formulas as kam/normalform_arb.py: spectrum)",
            validation="s1, s2, alpha and rho reproduce the eight batch-1 certificates "
                       "to 1e-8..1e-13 (rows 1, 2, 3, 9, 10, 36, 39, 40)",
            nonres="min |k1 a1 + k2 a2 - m|, 1<=|k1|+|k2|<=4, m in [-2,2]",
            div2="min |k.a - a_i|, |k|=2 (alpha units); div2_gap_mu = 2 sin(pi * gap) "
                 "is the same quantity in the multiplier plane",
            resolution="float64: s to about 1e-8, gaps below 1e-8 are at the noise floor",
        ),
        thresholds=TH,
        exclusions=dict(
            published=list(PUBLISHED), own_certificates=list(OURS),
            partners=("rows sharing a T* with a certified/published row are flagged by "
                      "'partner' but not excluded and not re-ranked"),
        ),
        counts=dict(
            twistscreened=len(t2),
            viable_pool=len(pool),
            not_twist_screened=unknown,
            s_margin_ge_1e_3=sum(1 for r in rows if (r.get("s_margin") or -9) >= 1e-3),
            s_margin_ge_1e_1=sum(1 for r in rows if (r.get("s_margin") or -9) >= 1e-1),
            near_parabolic=sum(1 for r in rows if r.get("s_margin") is not None and r["s_margin"] < 1e-3),
            rho_ge_0_1=sum(1 for r in rows if (r.get("rho") or 0) >= 0.1),
        ),
        pool_top=[dict(row=r["row"], region=r["region"], T=r["T"], steps=r["steps"],
                       rho=r["rho"], s_margin=r["s_margin"], div2_gap=r["div2_gap"],
                       krein_gap=r["krein_gap"], partner=r["partner"]) for r in pool[:40]],
        rows=rows,
    )
    out = RESULTS / "screening.json"
    out.write_text(json.dumps(doc, indent=1))
    print("wrote", out, "rows", len(rows))
    print(json.dumps(doc["counts"], indent=1))
    print(f"{'row':>5} {'region':<18} {'T':>8} {'steps':>6} {'rho':>6} {'s_margin':>9} {'div2':>9} {'krein':>6}")
    for r in pool[:25]:
        print(f"{r['row']:>5} {r['region']:<18} {r['T']:8.2f} {r['steps']:>6} "
              f"{r['rho']:6.3f} {r['s_margin']:9.2e} {r['div2_gap']:9.2e} {r['krein_gap']:6.3f}")


if __name__ == "__main__":
    main()
