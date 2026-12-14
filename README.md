# KAM certificate for HHT three-body orbit no. 6

Computer-assisted certificate that the periodic solution of the planar equal-mass Newtonian
three-body problem at zero angular momentum near **Hristov–Hristova–Tanikawa catalogue
row 6** is accumulated by invariant two-tori, with the figure-eight orbit (row 1) carried
along as a regression against published values.

Author: **Dongkeun Lee** · 14 December 2026 · MIT licence (code) / CC BY 4.0 (text)
Repository: <https://github.com/cosmooslee/three-body-hht6-kam>
DOI: [10.5281/zenodo.25178100](https://doi.org/10.5281/zenodo.25178100) (version 1.0.0; all versions: [10.5281/zenodo.25178099](https://doi.org/10.5281/zenodo.25178099))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25178099.svg)](https://doi.org/10.5281/zenodo.25178099)

---

## Result

On a fixed energy section in the reduced (zero angular momentum) coordinates, the
same-orientation return map of the row 6 orbit has a fixed point that passes four
independent-enclosure tests:

| Stage | What is certified | Row 6 |
|---|---|---|
| ① existence, uniqueness | Krawczyk test with the correct residual derivative `DF = D𝒫 − I`, full interval image, strict inclusion | `‖CF‖_∞ < 1.167×10⁻⁴⁴`, `‖I − C·DF(X)‖_∞ < 1.274×10⁻²¹`, ratio `< 1.167×10⁻⁹`, box radius `≈10⁻³⁵` |
| ② linear stability | exact 4×4 symplectic return derivative; two simple multiplier pairs on the unit circle | `s₁ = −0.27757720052872943916 ± 5×10⁻²¹`, `s₂ = 1.08706253316245528999 ± 2×10⁻²¹`, Krein `(+1,−1)` |
| ③ non-resonance | all integer vectors of order 1–4, all 40 quadratic divisors | min `|k·α − n| > 0.024975252946755370725`; min divisor `> 0.281345267285379056842` |
| ④ twist | enclosed cubic Birkhoff normal form; torsion matrix `D` with `det D ≠ 0` | `D = [[−1707.811355, −3246.031111],[−3246.031111, −1100.629213]]`, **`det D ∈ [−8 657 050.913, −8 657 050.851]`** |

Stages ①–④ are also checked by **separately written verifiers**:

* `independent.py` — existence and period from a separate implementation (own 235-bit
  fixed-point interval arithmetic, integer Taylor models, Gronwall estimates, own crossing
  count, landing and Krawczyk test). Row 6: passed. Row 1: passed.
* `verify_twist.py` — stage ④ from a real-symplectic formulation: certified real root
  isolation of the reciprocal characteristic polynomial, real spectral projectors, a
  Darboux frame, a real 20×20 homological equation, and two independent readouts of the
  action Hessian. It never uses a complex eigensolver and never imports producer code.
  Row 6: `32/32 PASS`, own `det D = −8 657 050.8821903620 ± 0.0303`; row 1: `37/37 PASS`,
  own `det D = −15.372379774513404 ± 1.3×10⁻¹¹`, inside the printed Kapela–Simó interval.

The KAM conclusion then follows from the cited criterion (Kapela–Simó 2017 §5.2; Nguyen's
satellite note, Theorem 5) applied as an **external theorem**: every neighbourhood of the
fixed point contains invariant two-dimensional tori of positive total measure.

## What this is not

* **Not peer reviewed.** No external referee has checked it; no acceptance is implied.
* **Not a priority claim.** Nguyen's row-88 figure-eight-satellite computation is prior work.
  This is a further catalogue example computed with an Arb-based, reproducible pipeline.
* **Not Lyapunov stability.** The invariant 2-tori do not separate the 4-dimensional section.
  Nothing is claimed about asymptotic stability, about trajectories far from the orbit, or
  about robustness under changes of mass or angular momentum.
* **One jet, two normal forms.** Both stage-④ computations consume the same enclosed cubic
  return jet. The verifier checks the normal-form algebra, not the provenance of that jet.
  The weakest link, named by the author of the verifier, is the row 6 cubic jet with maximum
  coefficient radius `4.43×10⁻⁷`; an outside referee should first reconstruct that jet
  independently, including every mixed cubic coefficient and the implicit final-section time
  correction.
* Row 2 (Moth I) is not claimed. It was used as a local stress test only. Row 6's closest
  approach is `0.3605`; the often-quoted `0.079` belongs to Moth I.

## Reproduce

Python 3.12 and `python-flint 0.9.0` (FLINT 3.6.0). No compiler, CAPD, MPFR headers,
NumPy or SciPy needed. Roughly 6 minutes of single-machine compute for both rows on 4 CPUs.

```bash
python -m pip install --only-binary=:all: -r requirements.txt
sha256sum -c SHA256SUMS          # verify the package first
python replay.py 1 --workers 2   # four stages + separate existence check (row 1)
python replay.py 6 --workers 7   # same for row 6
python verify_twist.py           # stage ④, independent verifier, both rows
python test_verify_twist.py      # adversarial tests of the stage-④ verifier
python independent.py 6 2        # separate existence/period verifier only
python checks.py                 # row 1 regression + refusal tests
python review.py                 # cross-file rational links
```

`replay.py` regenerates the disposable step caches (≈104 MiB for row 6) and every
certificate; it prints `Four-stage run and separate existence check accepted.` on success and
exits non-zero otherwise. The local reproduction of this package reproduced `plan*`, `jet*`,
`events*` and `torsion*` byte for byte.

A completely fresh adaptive step plan: `python replay.py 6 --workers 7 --new-plan`.

## Files

| Path | Contents |
|---|---|
| `FINAL_ROW6_PROOF.md` | the certificate: all numbers, both rows, reproduction, limitations |
| `AUDIT.md` | referee report: the validated time-tail theorem and proof, the audit table, the return-map and reversor argument, manuscript wording |
| `VERIFICATION_LOCAL.md` | record of the reproduction described above |
| `TWIST_README.md` | derivation and conventions of the independent twist verifier |
| `kam/tm_cauchy.py` | validated time tail (polynomial-defect induction, no extrapolation) |
| `kam/normalform_arb.py` | enclosed Birkhoff normal form and cubic sensitivities |
| `kam/local.py`, `kam/ring.py`, `kam/algebra.py`, `kam/series.py` | propagation core |
| `plan.py build.py verify.py check_events.py catalogue.py finish.py` | the four-stage pipeline |
| `independent.py` | separate existence and period verifier |
| `verify_twist.py`, `test_verify_twist.py` | independent stage-④ verifier and tests |
| `rows.json`, `run*.json`, `plan*.json`, `jet*.json`, `events*.json`, `torsion*.json`, `independent*.json`, `twist_independent*.json` | inputs and certificates with rational endpoints |
| `logs/`, `twist_run.log` | measured runs |
| `SHA256SUMS` | manifest of this package (verify before running) |

## Data and references

* I. Hristov, R. Hristova, K. Tanikawa, *New Astronomy* **125** (2026) 102528,
  <https://arxiv.org/abs/2510.22802>; catalogue and 100-digit initial conditions
  <https://db2.fmi.uni-sofia.bg/3bodystab971/>.
* T. Kapela, C. Simó, *Nonlinearity* **30** (2017) 965–986,
  <https://doi.org/10.1088/1361-6544/aa4ff3>.
* D. Nguyen, figure-eight satellite KAM proof (Zenodo 24517889) and Moth II KAM stability
  note (Zenodo 24237402).
* python-flint 0.9.0 and FLINT 3.6.0 (`arb`, `acb_mat`).

## Citing

See `CITATION.cff`. BibTeX:

```bibtex
@software{lee_hht6_kam_2026,
  author  = {Lee, Dongkeun},
  title   = {Computer-assisted KAM certificate for HHT three-body orbit no. 6
             (with figure-eight regression)},
  year    = {2026},
  version = {1.0.0},
  license = {MIT},
  note    = {Arb/FLINT interval-arithmetic certificate; not peer reviewed}
}
```
