# Spatial (3D) three-body KAM certificates — v1.6.0 — one-command reproduction pack

**What this is.** A self-contained mirror of the published Zenodo record **v1.6.0**
(`10.5281/zenodo.25607159`, 64 files, 12.13 MB, CC-BY-4.0, published 2026-12-25) plus a
small, from-scratch verification harness that lets a third party on a clean Linux machine
re-check the main claims of the three certified spatial three-body periodic orbits
`O_6(1.7)`, `O_3(1.3)`, `O_2(0.5)` (m1 = m2 = 1, m3 ≠ 1, Li & Liao 2025 catalogue) in
about **1–2 minutes**.

> **Honest scope.** This pack does *not* ship any proprietary solver source code and does
> not re-run the producer's validated 4-stage interval-arithmetic pipeline (that needs the
> producer engine and hours of compute). What it does instead is:
> (a) re-check the published certificate numbers in **exact rational arithmetic** from
> their raw interval endpoints, and (b) **independently re-integrate** the orbits at
> 256-bit precision with an ODE integrator written from scratch in this pack
> (`verify/verify_integrate.py`), including the Floquet spectrum of the representative
> orbit. See *Limits* below.

> **v1.7.0 mirror added (2026-12-25).** `data/zenodo_v170/` is a byte-identical 56-file
> mirror of the published Zenodo record **v1.7.0** (`10.5281/zenodo.25618481`,
> <https://zenodo.org/records/25618481>, 56 files, 22.56 MB, CC-BY-4.0), batch 2 of disjoint
> unequal-mass spatial orbits: `O_5(1.2)` (`o5_m12`), `O_13(0.9)` (`o13_m09`),
> `O_2(1.8)` (`o2_m18`) — all four-stage PASS plus independent 235-bit stage-1 PASS.
> Check the mirror with `python3 verify/verify_mirror_v170.py` (112/112 checks: 55 rows of
> `ZENODO_FILE_MAP_v1.7.0.tsv` + the record's `SHA256SUMS.txt` 54 entries). The layers 2-3
> verifiers above still audit the v1.6.0 certificates only.

> **v1.8.0 mirror added (2026-12-25).** `data/zenodo_v180/` is a byte-identical 45-file
> mirror of the published Zenodo record **v1.8.0** (`10.5281/zenodo.25626519`,
> <https://zenodo.org/records/25626519>, 45 files, 40.54 MB, CC-BY-4.0), batch 3 of disjoint
> unequal-mass spatial orbits: `O_4(1.5)` (`o4_m15`), `O_17(1.6)` (`o17_m16`),
> `O_20(1.7)` (`o20_m17`) — all four-stage PASS plus independent 235-bit stage-1 PASS, 32/32
> package checks. Together with v1.7.0 this gives **6 certified orbits** of the 19-orbit
> disjoint list (v1.6.0's three orbits are listed separately). Check the mirror with
> `python3 verify/verify_mirror_v180.py` (90/90 checks: 44 rows of
> `ZENODO_FILE_MAP_v1.8.0.tsv` + the record's `SHA256SUMS.txt` 43 entries). The layers 2-3
> verifiers above still audit the v1.6.0 certificates only.


---

## What is checked (4 layers)

| Layer | Script | What is verified | Time |
|---|---|---|---:|
| **1a** | `sha256sum -c SHA256SUMS` | every file of this pack (including the mirrored data) | ~0.5 s |
| **1b** | `verify/verify_mirror.py` | `data/zenodo_v160/` is **byte-identical** to Zenodo record 25607159: 63 rows of the record's own `ZENODO_FILE_MAP` (sha256 + md5 + size) + the record's package-level `SHA256SUMS` (61 entries) → 127 checks | ~0.1 s |
| **2** | `verify/verify_certificates.py` | exact rational audit of the three certificate JSONs (no verdict is trusted blindly): hash chain of the 7 producer files, box X = centre ± 1e-29, **K ⊂ X**, **S6K ⊂ X**, **Krawczyk ratio ‖K−centre‖/r < 1** recomputed from raw endpoints, T/2 S-fixed box, period interval ⊇ refined T, Hamiltonian **recomputed** from the refined (z0,vx,vy,vz) inside the certified energy interval, \|L\| = μ, s_i = 2cos(2πα_i) with \|s_i\| < 2, non-resonance gaps over \|k\|₁ ≤ 4, det D interval excludes 0, independent 235-bit verifier record consistency, candidate-list / duplicate-0 log → 18 checks per orbit (54 total) | ~0.1 s |
| **3** | `verify/verify_integrate.py` | independent **256-bit Taylor re-integration** (new code, FLINT `arb`, no project engine imported): period closure ‖Φ_T(y0)−y0‖, T/2 reversor symmetry (S = time reversal ∘ R_z(π) ∘ (1↔2)), energy and angular-momentum conservation, H inside certified interval, \|L\| = μ, interior section crossings (x·y = 0); plus the **Floquet spectrum** of `o6_m17` (12×12 monodromy by finite differences → mpmath eigenvalues → rotation numbers α, s = 2Re λ, non-resonance gap) compared with the certificate → 22 checks | ~12 s (+34 s spectrum) |

Total: **277 checks**, ~50 s on an ordinary x86_64 VM (Python 3.12); comfortably under
5 minutes including the Docker image build.

### The three certified orbits (from the v1.6.0 record)

| tag | orbit | m3 | T | α (rotation numbers) | min angle gap | K/r (producer) | K/r (independent 235-bit) | det D |
|---|---|---:|---:|---|---:|---:|---:|---|
| `o6_m17` | O₆(1.7) | 1.7 | 9.77304720046027 | 0.336957, 0.260373, 0.215057 | 0.003824 | 3.668e-6 | 3.403e-9 | −2.3206e6 |
| `o3_m13` | O₃(1.3) | 1.3 | 8.22407685278557 | 0.116388, 0.097187, 0.020391 | 0.001189 | 1.628e-4 | 9.557e-7 | −8.965…−7.915 |
| `o2_m05` | O₂(0.5) | 0.5 | 4.05918789977158 | 0.307414, 0.064137, 0.000864 | 0.000864 | 4.191e-8 | 4.306e-11 | 1.250…1.514 |

Each certificate: 4 stages PASS (1 existence/Krawczyk, 2 linear stability, 3 non-resonance,
4 third-order Birkhoff twist) plus an independent 235-bit fixed-point stage-1 verification.
All three orbits are disjoint from the 185 equal-mass rows of OpenPhysics-Bench
(arXiv:2612.37210v1) and from the 10 previously certified spatial orbits.

---

## ① Docker — 2 lines

```bash
cd repro_pack
docker build -t cosmospace-kam-repro-v1.6.0 . && docker run --rm cosmospace-kam-repro-v1.6.0
```

(`python:3.11-slim` + `pip install -r requirements.txt` = `python-flint==0.9.0`,
`mpmath==1.3.0`; works on x86_64 and aarch64 Debian-based images. Extra arguments are
passed to `verify_all.sh`, e.g. `docker run --rm cosmospace-kam-repro-v1.6.0 --spectra all`.)

## ② Local Python (no Docker)

```bash
cd repro_pack
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
bash verify_all.sh
```

Requires Python ≥ 3.10 (tested on 3.11 and 3.12), Linux x86_64 or aarch64. The only
third-party packages are `python-flint` and `mpmath`; everything else is the standard
library. `verify_all.sh` exits **0 iff every check passed**; a single failed check → exit ≠ 0.
Results and machine-readable JSON reports are written to `repro_pack/results/`.

Options: `bash verify_all.sh --spectra all` (Floquet spectra of all three orbits, ~2 min
more), `bash verify_all.sh --spectra none` (skip the spectrum, ~12 s).

## ③ Expected time and output

About **50 s** total (2–4 s for layers 1–2, ~12 s for the three base integrations, ~34 s
for the `o6_m17` Floquet spectrum) on one core; no parallelism is used.

```
==============================================================================
 CosmoSpace v1.6.0 — one-command reproduction check
 Zenodo DOI 10.5281/zenodo.25607159 | cosmooslee/three-body-hht6-kam
 Python: Python 3.12.16
 python-flint 0.9.0 (FLINT 3.6.0), mpmath 1.3.0
==============================================================================
...
 Layer 2: PASS  (54/54 checks, 0.05 s) -> results/layer2.json
[PASS] o6_m17  O_6(1.7)  m3=1.7  T=9.7730472005  10/10 checks  (3.8 s + spectrum 33.8 s)
    PASS  period_closure_residual_lt_1e-25   {"residual": 3.236e-32, "steps": 395, ...}
    PASS  half_period_reversor_symmetry_residual_lt_1e-25   {"residual": 9.949e-33, ...}
    PASS  energy_and_angular_momentum_conservation_lt_1e-25   {"dH": 2.20e-33, "dL": 1.42e-34}
    PASS  H_inside_certified_energy_interval   {"H": -2.3749666828005527, ...}
    PASS  absL_equals_certified_angular_momentum_mu   {"absL": 0.5065344747230562, ...}
    PASS  section_interior_crossings_count_equals_certificate   {"sampled_interior_crossings": 7, ...}
    PASS  three_elliptic_pairs_found   {"n_pairs": 3, "n_trivial_near_1": 6, ...}
    PASS  floquet_angle_alpha_matches_certificate_lt_1e-6
    PASS  floquet_s_eq_2Re_lambda_matches_certificate_lt_1e-6
    PASS  nonresonance_gap_from_floquet_matches_certificate_lt_1e-6
...
================================================================================================
 CosmoSpace — spatial (3D) three-body KAM certificates v1.6.0 — REPRODUCTION SUMMARY
================================================================================================
 L   LAYER / ITEM                                              CHECKS   PASS  FAIL  STATUS  TIME
 1  repro_pack SHA-256 (SHA256SUMS, 74 files)                     74     74     0  PASS
 1  Zenodo v1.6.0 mirror (sha256+md5+size vs record map)         127    127     0  PASS    0.05 s
 2  certificate audit — o6_m17 O_6(1.7) m3=1.7                    18     18     0  PASS
 2  certificate audit — o3_m13 O_3(1.3) m3=1.3                    18     18     0  PASS
 2  certificate audit — o2_m05 O_2(0.5) m3=0.5                    18     18     0  PASS
 3  independent integration — o6_m17 O_6(1.7) m3=1.7              10     10     0  PASS   4.2 s + spectrum 36.1 s
 3  independent integration — o3_m13 O_3(1.3) m3=1.3               6      6     0  PASS   5.6 s
 3  independent integration — o2_m05 O_2(0.5) m3=0.5               6      6     0  PASS   3.3 s
 -----------------------------------------------------------------------------------------------
    TOTAL                                                        277    277     0  PASS    51 s
================================================================================================
 OVERALL: PASS   (277/277 checks, wall 51 s)  exit 0
================================================================================================
```

(The timings are from the v1.6.0 pack test run on an x86_64 Linux VM, Python 3.12.16,
python-flint 0.9.0 / FLINT 3.6.0, single process, `nice -n 5`.)

Recomputed Floquet numbers for `o6_m17` (independent integrator, finite-difference 12×12
monodromy, 256-bit arithmetic, δ = 1e-14):

```
alpha recomputed : 0.3369570913363853, 0.2603730785404733, 0.2150569593136673
alpha certificate: 0.3369570913364047, 0.2603730785405878, 0.2150569593157108
max |α diff| 2.0e-12 · |λ|−1 max 1.8e-11 · non-resonance gap 0.0038238050649 (cert 0.0038238050625)
```

## ④ Links

- **Zenodo v1.8.0 (latest, 45 files):** DOI [`10.5281/zenodo.25626519`](https://doi.org/10.5281/zenodo.25626519) — https://zenodo.org/records/25626519
- **Zenodo v1.7.0 (56 files):** DOI [`10.5281/zenodo.25618481`](https://doi.org/10.5281/zenodo.25618481) — https://zenodo.org/records/25618481
- **Zenodo v1.6.0 (this data, 64 files):** DOI [`10.5281/zenodo.25607159`](https://doi.org/10.5281/zenodo.25607159) — https://zenodo.org/records/25607159
- **Concept DOI (all versions):** `10.5281/zenodo.25593996` (v1.5.0 → v1.8.0)
- **GitHub:** https://github.com/cosmooslee/three-body-hht6-kam (this pack: `repro_pack/`)
- **HuggingFace dataset (lightweight manifests):** https://huggingface.co/datasets/yidoedition/cosmospace-kam-stability-archive
- **Prior work compared against:** Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial
  three-body orbits, and their continuation to unequal masses*, arXiv:2612.37210v1 (2026);
  OpenPhysics-Bench/three-body-stability. Source catalogue: Li & Liao 2025, arXiv:2508.08568.

Optional online cross-check against the live record (needs internet):
`python3 verify/verify_zenodo_online.py`

---

## What is in `data/zenodo_v160/`

The 64 files of the Zenodo record with the record's flat names, e.g.
`o6_m17__cert_o6_m17.json` (= `orbits/o6_m17/cert_o6_m17.json` in the package),
`o6_m17__refined.json`, `o6_m17__frame.json`, `o6_m17__independent1.json`,
`o6_m17__plan.json`, `o6_m17__jet_o6_m17.json`, `o6_m17__birkhoff8d_results.json`,
`*-log`s, `candidate_list_disjoint.json`, `duplicate_zero_assert_log.json`,
`ZENODO_FILE_MAP_v1.6.0.tsv`, `SHA256SUMS`, `package_manifest.json`, scripts/screening.
No engine source code and no secrets are included (the pack contains only the public
record).

## Limits (what a reader should *not* conclude)

1. **The 4-stage interval proof is not re-executed.** Stage 1's validated Taylor chain
   (1268 / 1231 / 744 producer steps; 1503 / 2772 / 2036 independent 235-bit steps) is
   not re-run here — the pack does not contain the solver. What *is* re-done: exact
   rational re-checking of the certificate's own interval data (K ⊂ X, Krawczyk ratio < 1,
   energy/period/|L|/α/gaps), and an independent 256-bit re-integration showing the orbit
   closes to ~1e-32 (≪ box radius 1e-29) and has the claimed symmetry and invariants.
2. **The Birkhoff twist (stage 4) is checked only in the sense** "the certified det D
   interval does not contain 0"; the 84-monomial normal form is not recomputed.
3. **The Floquet spectrum is numerical** (finite differences, not interval arithmetic):
   agreement with the certificate is ~1e-11, not a proof.
4. **Candidate disjointness** from OpenPhysics-Bench is taken from the published
   `duplicate_zero_assert_log.json` (all checks ok) and candidate list (22 entries).
5. Not peer reviewed (preprint archive, CC-BY-4.0).

---

## 한글 요약

- 이 팩 = **Zenodo v1.6.0 레코드(DOI `10.5281/zenodo.25607159`, 64파일) 그대로의 미러 + 독립 검증 하네스**.
- **도커 2줄**: `docker build -t cosmospace-kam-repro-v1.6.0 . && docker run --rm cosmospace-kam-repro-v1.6.0`
- **로컬 실행**: `python3 -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt && bash verify_all.sh`
- **검증 4계층**: ① 팩 전체 SHA-256, ② Zenodo 레코드와 바이트 동일(127검사), ③ 인증서 JSON 유리수 정확연산 재검산(3궤도 × 18검사), ④ 256비트 테일러 적분기 새로 작성해 3궤도 재적분(주기 폐합 ~3e-32, T/2 대칭 ~1e-32, 에너지·각운동량 보존) + 대표 궤도 `o6_m17`의 Floquet 스펙트럼(α 12자리 일치, 비공명 간극 일치).
- **소요 ~50초**(스펙트럼 포함, 단일 프로세스). 전부 PASS면 `exit 0`, 해시가 1바이트라도 다르면 `exit≠0`.
- **안 하는 것**: 생산자 4단계 구간산술 체인을 처음부터 다시 돌리지는 않음(엔진 비공개·수 시간). twist는 인증서의 det D 구간이 0을 포함하지 않는다는 것만 확인.
- 관련 링크: GitHub `cosmooslee/three-body-hht6-kam/repro_pack`, HuggingFace `yidoedition/cosmospace-kam-stability-archive`, Zenodo `10.5281/zenodo.25607159`.
