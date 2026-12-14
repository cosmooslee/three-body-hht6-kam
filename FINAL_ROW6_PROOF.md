# Final certificate — HHT rows 1 and 6

**Author:** Dongkeun Lee
**Date:** 14 December 2026
**Scope:** computer-assisted certificate for two periodic orbits of the planar equal-mass
Newtonian three-body problem at zero angular momentum (Hristov–Hristova–Tanikawa catalogue,
arXiv:2510.22802), with the KAM conclusion of Kapela–Simó applied as an external theorem.

This file replaces every earlier local certificate. The withdrawn material is in
`three-body-kam/out/withdrawn_2026-12-14/`; see its `WITHDRAWAL.md` for what was wrong.

---

## 1. What is claimed

For each orbit, on a fixed energy section and in the reduced (angular-momentum zero)
coordinates:

1. **Existence and uniqueness** of a fixed point of the same-orientation return map in an
   explicit box, by a Krawczyk test with the full interval image (stage ①);
2. **Linear stability**: two simple multiplier pairs on the unit circle, with the exact
   trace roots enclosed (stage ②);
3. **Non-resonance** through order four, over all integer vectors of order 1 to 4, and all
   quadratic divisors of the Birkhoff normal form (stage ③);
4. **Twist**: an enclosed cubic Birkhoff normal form whose torsion matrix `D` has a
   determinant bounded away from zero (stage ④).

Stages ①–④ plus a separate existence/period verifier pass for **row 6** (HHT no. 6, 42
syzygies) and for **row 1** (figure-eight, used as the regression against the published
Kapela–Simó values). Stage ④ is additionally checked by an independently written verifier
that shares no code with the producer of `D`.

**Criterion used (external theorem).** Let a real-analytic symplectic map on a
four-dimensional symplectic manifold have a fixed point with simple multipliers
`λ_j, λ̄_j` on the unit circle, `j = 1,2`, suppose `λ₁^{k₁}λ₂^{k₂} ≠ 1` for every integer
pair with `1 ≤ |k₁|+|k₂| ≤ 4`, and suppose the torsion matrix of its cubic Birkhoff normal
form has non-zero determinant. Then every neighbourhood of the fixed point contains
invariant two-dimensional tori whose union has positive measure (Kapela–Simó 2017 §5.2;
Nguyen's satellite note, Theorem 5). Cf. T. Kapela and C. Simó, *Nonlinearity* **30**
(2017) 965–986, doi:10.1088/1361-6544/aa4ff3.

The result is a reproducible computer-assisted computation. It is **not** peer reviewed,
and it does **not** establish Lyapunov stability, confinement of nearby trajectories, the
distance to the boundary of the KAM region, or stability under changes of mass or angular
momentum. Priority is not claimed: Nguyen's row-88 figure-eight-satellite proof is prior
work, and row 6 is a further catalogue example in the figure-eight region computed with an
Arb-based pipeline.

## 2. Row 6 (HHT catalogue no. 6)

Initial condition (100-digit catalogue strings, rescaled to outer separation 2):
`v_x = 0.25543093565075946259`, `v_y = 0.51638583901511426327`, catalogue period
`35.043087`, catalogue scale `T* = 64.655422`. Energy `H = -1.504302` fixed from the printed
velocities; `p₃ > 0` branch (the increasing crossing branch; the printed vertical coordinate
is reflected).

| Quantity | Enclosed result |
|---|---|
| Fixed steps / crossings / syzygy word | 2,320 steps, 42 crossings, `(213)¹⁴`, no earlier labelled return |
| Initial box | symmetric radius `≈ 10⁻³⁵` about the dyadic centre |
| Max. time-tail bound on the enlarged complex boxes | `< 7.20 × 10⁻³⁵` |
| ① `‖CF(z_c)‖_∞` | `< 1.167 × 10⁻⁴⁴` |
| ① `‖I − C·D𝒫(X)‖_∞` (true `DF = D𝒫 − I`) | `< 1.274 × 10⁻²¹` |
| ① Krawczyk inclusion ratio | `< 1.167 × 10⁻⁹` |
| Period (return time) | `[35.0430870216673892231023115975993789, 35.0430870216673892231023115975993874]` |
| Distance of the exact printed section point to the centre | `< 2.31 × 10⁻³²` |
| ② trace roots `s₁, s₂` | `−0.27757720052872943916 ± 5×10⁻²¹`, `1.08706253316245528999 ± 2×10⁻²¹` |
| ② frequencies `α_j` (cycles per return) | `0.272160427320195450097`, `0.158543465092658278983` |
| ② Krein signs (decreasing real part) | `(+1, −1)`; minimum multiplier separation `> 0.1567631799850` |
| ③ minimum angular gap `|k·α − n|` | `> 0.024975252946755370725` at `(−3,−1)` |
| ③ minimum quadratic divisor | `> 0.281345267285379056842` |
| Final jet radii (linear / quadratic / cubic) | `< 2.84×10⁻²²`, `< 1.421×10⁻¹⁴`, `< 4.429×10⁻⁷` |
| ④ `D₁₁` | `[−1707.811355, −1707.811349]` |
| ④ `D₁₂` | `[−3246.031111, −3246.031102]` |
| ④ `D₂₁` | `[−3246.031111, −3246.031102]` (different exact endpoints) |
| ④ `D₂₂` | `[−1100.629213, −1100.629209]` |
| ④ asymmetry `D₁₂ − D₂₁` | contains `0`, absolute bound `7.71×10⁻⁶` |
| ④ **`det D`** | **`[−8657050.913, −8657050.851]`**, `0 ∉` |
| ④ cubic radius sufficient for the determinant test | `1.64` (actual `4.43×10⁻⁷`) |

## 3. Row 1 (figure-eight) — regression against published values

311 fixed steps, 6 crossings.

| Quantity | Enclosed result | Published (Kapela–Simó) |
|---|---|---|
| `s₁, s₂` | `−0.59519333503742589737…`, `1.99719996418407677703…` | match |
| Krein signs | `(+1, −1)` | match |
| `D` | `[[−37.524349272048, 3.502161216538],[3.502161216538, 0.080959328780]]` (radii `≤ 6.3×10⁻¹³`) | inside printed intervals |
| `det D` | `[−15.30307931659670…, −15.30307931658210…]` | inside |
| `det D` after the `2π` rescaling (factor `(T/2π)^{2/3}`) | `−15.3723797745 ± 2.1×10⁻¹¹` | `[−15.373, −15.372]` |

## 4. Independent verifications

| Verifier | Independence | Row 6 | Row 1 |
|---|---|---|---|
| `independent.py` (existence + period) | imports no producer module; own 235-bit fixed-point interval arithmetic, integer Taylor models, Gronwall bounds, own crossing count, landing, Krawczyk test | `Independent existence and period check passed 6` (91 s at 2 workers); own Krawczyk defect `< 0.000885`, own period width `< 3.55×10⁻³⁶`, inside the submitted period | `…passed 1` (12 s) |
| `verify_twist.py` (stage ④) | real-symplectic formulation, certified real root isolation of the reciprocal characteristic polynomial, real spectral projectors, Darboux frame, real 20×20 homological equation, two independent readouts (`D_hessian`, angular-drift `D`) — no complex eigensolver, no producer code | `32/32 PASS`; `det D = −8657050.8821903620 ± 0.0303` (Hessian) and `± 0.185` (angular), overlapping the delivered interval, `0` excluded | `37/37 PASS`; `det D = −15.372379774513404 ± 1.3×10⁻¹¹` scaled, inside the printed Kapela–Simó interval |
| `test_verify_twist.py` | adversarial: exact twist under a nonlinear symplectic conjugacy, conjugated zero twist, clean-room run with corrupted reference data (`exit 1`) | 3/3 OK | — |

The stage-4 verifier consumes the same enclosed cubic jet as the primary normal-form code.
It therefore verifies the normal-form *algebra* independently, not the provenance of the jet.
The author of the verifier names that jet (maximum cubic coefficient radius `4.43×10⁻⁷`)
as the weakest link of the certificate, and the independent reconstruction of the third-order
return jet — including every mixed cubic coefficient and the implicit final-section time
correction — as the first thing an outside referee should check.

## 5. Reproduction

Python 3.12 with `python-flint 0.9.0`. No compiler, CAPD, MPFR headers, NumPy or SciPy.
Inside `astra_delivery/HHT6/` (the shipped package root):

```bash
python -m pip install --only-binary=:all: -r requirements.txt
sha256sum -c SHA256SUMS          # verify the package first
python replay.py 1 --workers 2   # four stages + separate existence check, row 1
python replay.py 6 --workers 7   # same for row 6 (≈4 min with 7 workers; 272 s with 8 on 4 CPUs)
python verify_twist.py           # stage 4, independent verifier, both rows
python test_verify_twist.py      # adversarial tests for the stage-4 verifier
python independent.py 6 2        # separate existence/period only
python checks.py                 # row-1 regression + refusal tests
python review.py                 # cross-file rational links
python catalogue.py 1 ; python catalogue.py 6
```

Measured here (4 CPUs): `replay.py 6` 272 s total (build 212.1 s, verify 11.5 s,
events 0.6 s, normal form 0.2 s, independent 47.8 s); `replay.py 1` 37 s; `verify_twist.py`
0.03 s per row. Both replays reproduced `plan*.json`, `jet*.json`, `events*.json` and
`torsion*.json` **byte for byte** in the author's environment (Python 3.12.16);
only the timing fields of `run*.json` and `independent*.json` differ.
An independent reproduction under Python 3.12.3 (14 December 2026) gave
identical numerical content, with only the recorded `python` version string
in `jet1.json`/`torsion1.json` differing.

### Hashes (this package, generated after the local replays)

The package manifest is `SHA256SUMS` (74 entries, everything except the manifest itself);
verify it with `sha256sum -c SHA256SUMS`. `SHA256SUMS.as_delivered` is the manifest of the
pipeline package as delivered, before any local replay, for auditing that nothing shipped
was silently altered. The SHA-256 of `SHA256SUMS` itself is published with the release
record, not inside it. Key files:

```
AUDIT.md          4b8004c0c3ef0b96e4814d7fd007560e99f04383e1397df7f7b6fb6645e17fd0
jet6.json         4ab21fce2cbfe7794ef95c0f7889b986a2b43a810ee9a9bdd99c5646262de03b
```

See `SHA256SUMS` for every file.

## 6. Files

| Path | Contents |
|---|---|
| `AUDIT.md` | Full referee report: the time-tail theorem and proof, the gap table, the return-map argument, the quantitative results, manuscript wording |
| `FINAL_ROW6_PROOF.md` | this certificate |
| `kam/tm_cauchy.py` | validated time tail (coefficient-defect induction) |
| `kam/normalform_arb.py` | enclosed Birkhoff normal form and cubic sensitivities |
| `kam/local.py`, `kam/ring.py`, `kam/algebra.py`, `kam/series.py` | propagation, jet ring, algebra, series |
| `plan.py build.py verify.py check_events.py catalogue.py finish.py` | the four-stage pipeline |
| `independent.py` | separate existence and period verifier |
| `verify_twist.py`, `test_verify_twist.py`, `TWIST_README.md` | stage-4 independent verifier, its tests and derivation |
| `rows.json run*.json plan*.json jet*.json events*.json torsion*.json independent*.json twist_independent*.json` | inputs and certificates, rational endpoints |
| `logs/`, `twist_run.log`, `VERIFICATION_LOCAL.md` | measurements |

## 7. Honest limitations

1. **Not peer reviewed.** The criterion is cited, not reproved; the computation has had no
   external referee.
2. **One jet, two normal forms.** Both stage-4 computations take the same enclosed cubic
   return jet as input. Jet provenance rests on the pipeline of stages 2–3 and on the
   separate existence/period verifier for existence and period only.
3. **Row 2 is not claimed.** Moth I was used as a local stress test (close encounter
   `0.0794`); no KAM certificate is issued for it.
4. **Row 6's closest approach is `0.3605`**, not `0.079`; the smaller figure belongs to
   Moth I.
5. **`T` in `kam2_*` was the catalogue value**, not a return-time enclosure. The withdrawn
   certificates are archived and must not be cited.
6. **Novelty.** Row 88 of Nguyen (2026) is a prior figure-eight-satellite KAM computation.
   This work is a further computation on HHT no. 6 with reproducible Arb certification and a
   separately authored stage-4 verifier. No "world first" claim is made.
7. **Not Lyapunov stability.** The invariant two-tori do not separate the four-dimensional
   section; no statement is made about asymptotic stability or about motion at a distance
   from the periodic orbit.

## 8. References

* I. Hristov, R. Hristova, K. Tanikawa, *New Astronomy* **125** (2026) 102528,
  arXiv:2510.22802; catalogue `https://db2.fmi.uni-sofia.bg/3bodystab971/` (100-digit
  initial conditions `ics_971_100.txt`, syzygy sequences `syzygies971.txt`).
* T. Kapela, C. Simó, *Nonlinearity* **30** (2017) 965–986,
  doi:10.1088/1361-6544/aa4ff3.
* D. Nguyen, figure-eight satellite KAM proof (Zenodo 24517889, Nov 2026) and Moth II KAM
  stability note (Zenodo 24237402) — prior work and the standard met here.
* python-flint 0.9.0 / FLINT 3.6.0 documentation (`arb`, `acb_mat`).
