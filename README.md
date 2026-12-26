# KAM certificates for HHT three-body orbits

Computer-assisted certificates that periodic solutions of the planar equal-mass Newtonian
three-body problem at zero angular momentum are accumulated by invariant two-tori, for
orbits of the **Hristov–Hristova–Tanikawa catalogue** (971 linearly stable orbits), with the
figure-eight orbit (row 1) carried along as a regression against published values.

Author: **Dongkeun Lee** · 19 December 2026 · MIT licence (code) / CC BY 4.0 (text)
Repository: <https://github.com/cosmooslee/three-body-hht6-kam>
This release (v1.4.0, 19 December 2026): version DOI on the Zenodo record
· v2.0.0 planar unequal-mass four-body and five-body package (26 December 2026): [10.5281/zenodo.25643822](https://doi.org/10.5281/zenodo.25643822) — five-body 7/7 independent 20D/16D re-verification
· v1.8.0 spatial (3D) package, batch 3 (25 December 2026): [10.5281/zenodo.25626519](https://doi.org/10.5281/zenodo.25626519)
· v1.3.0 package: [10.5281/zenodo.25329603](https://doi.org/10.5281/zenodo.25329603)
· v1.1.0 package: [10.5281/zenodo.25242800](https://doi.org/10.5281/zenodo.25242800)
· v1.0.0 package: [10.5281/zenodo.25178100](https://doi.org/10.5281/zenodo.25178100)
· all versions (points to the newest): [10.5281/zenodo.25178099](https://doi.org/10.5281/zenodo.25178099)

---

## Spatial (3D) three-body extension — paper 3 (21 December 2026)

`paper3_3d_unequal/` is a companion draft (29 pages, 14 tables) with four-stage
interval-arithmetic KAM certificates for **ten periodic orbits of the Li–Liao (2026)
spatial catalogue** (10,059 rows, m1 = m2 = 1), in an SO(3)-reduced 8D canonical chart:
the pilot `O9(1.0)` and nine C-engine orbits `O2(0.6)`, `O2(1.4)`, `O2(1.6)`, `O4(2.0)`,
`O2(0.4)`, `O1(1.5)`, `O7(1.9)`, `O21(0.7)` and `O36(0.9)` (the last closed on
21 December 2026). Every orbit closes all four stages — 6D Krawczyk with reversor and
half-period boxes, three elliptic multiplier pairs, order-4 non-resonance over 128 integer
vectors, and a 3×3 cubic Birkhoff twist `det D` excluding 0 — and passes the separate
235-bit stage-1 verifier (10/10, 43,435 steps). The 15 short-period screened candidates
give 6 certified / 9 out; the T ∈ [15, 40) extended screen (143 stable rows) yields four
threshold-pass rows (`O1(1.5)`, `O9(1.0)`, `O21(0.7)`, `O36(0.9)`), all certified.

* `paper3_3d_unequal/` — `main.tex`, `main.pdf`, tables, `data/`, `scripts/`,
  `SUBMISSION_KIT.md`, `reproduce_and_audit.py` (one-command audit: **AUDIT PASS**,
  26/26 checks, 68 hashed certificate files, verify_tables 2,391 checks).
* `expansion_3d_unequal/three_d_c_engine/` — C Taylor engine (`_fast8d.c`, `vf8_ext.inc`,
  `jet8.inc`), `multi_pipeline.py`, `verify_multi.py`, `finish_multi.py`,
  `indep_3d_multi.py`, `RESULTS_3D_MULTI.md`, and `orbits/<tag>/` (certificates, jets,
  frames, plans, independent-verifier records; the multi-hundred-MB step caches are
  excluded and regenerated locally).
* `expansion_3d_unequal/three_d_pilot/` — the `O9(1.0)` pilot (8D chart, verifier,
  `RESULTS_3D.md`); `expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt`
  — the catalogue used for the counts.

**Zenodo spatial (3D) batches (2026-12-25).** Three zero-overlap batches of disjoint
unequal-mass spatial orbits (m1 = m2 = 1, m3 ≠ 1, Li–Liao catalogue) are published as
Zenodo records and mirrored byte-identically in `repro_pack/data/`:

| version | DOI | orbits (all 4 stages PASS + independent 235-bit stage-1 PASS) | mirror |
|---|---|---|---|
| **v1.8.0** (batch 3) | [10.5281/zenodo.25626519](https://doi.org/10.5281/zenodo.25626519) | `O_4(1.5)` `o4_m15`, `O_17(1.6)` `o17_m16`, `O_20(1.7)` `o20_m17` | `repro_pack/data/zenodo_v180/` (45 files) |
| v1.7.0 (batch 2) | [10.5281/zenodo.25618481](https://doi.org/10.5281/zenodo.25618481) | `O_5(1.2)` `o5_m12`, `O_13(0.9)` `o13_m09`, `O_2(1.8)` `o2_m18` | `repro_pack/data/zenodo_v170/` (56 files) |
| v1.6.0 (batch 1) | [10.5281/zenodo.25607159](https://doi.org/10.5281/zenodo.25607159) | `O_6(1.7)` `o6_m17`, `O_3(1.3)` `o3_m13`, `O_2(0.5)` `o2_m05` | `repro_pack/data/zenodo_v160/` (64 files) |

v1.7.0 + v1.8.0 certify **6 orbits** of the 19-orbit disjoint candidate list (v1.6.0's
three are listed separately); all nine are disjoint from the 185 equal-mass rows of
OpenPhysics-Bench (arXiv:2612.37210v1) and from the 10 earlier certified spatial orbits.
Each record passes its own package check (v1.8.0: `verify_package_v180.py` 32/32 checks,
43/43 `SHA256SUMS.txt`) and its mirrors are re-checked against the record file map by
`repro_pack/verify/verify_mirror_v180.py` (90/90 checks; v1.7.0: 112/112, v1.6.0: 127/127).
No engine source is included.

The same caveats apply as for the planar results: not peer reviewed, no priority claim,
and closure in the full inertial frame is verified numerically, not enclosed.

---

## Planar unequal-mass four-body and five-body extensions (25–26 December 2026)

`expansion_4body_5body/` is a public verification package (no engine source) for the two
newest planar unequal-mass results, certified with the same four-stage KAM pipeline as the
three-body track:

* `expansion_4body_5body/four_body_ext14/` — **unequal-mass planar four-body orbits 53–55
  plus backup `m402`** (extension 14, λ 3.80→4.20; masses `m=(1, λ, 1, λ)`): `m401`
  (θ=5π/12, λ=4.01, T=24), `hept_m420` (θ=3π/7, λ=4.20, T=56), `dc_m409` (θ=9π/22, λ=4.09,
  T=88) and backup `m402` (θ=5π/12, λ=4.02, T=24). All four pass stages 1–4 and the
  independent 16D stage-1/3 re-check; `verify_ext_v2.py` gives **19/19 per tag, 76/76**.
  Cumulative four-body catalogue: 55 orbits (56 certificates including the backup).
* `expansion_4body_5body/five_body_idx0/` — **unequal-mass planar five-body (star + 4
  planets) candidate `idx0`, `fv=(0.6,1,1,1.6)`, τ=16π**: v2 tail propagation to k=1048 and
  stage 4 PASS with naive det D = −8.983709294×10²⁶ ± 6.1502×10²¹ and a sharp determinant
  enclosure excluding 0; independent 20D/16D re-verification of stages 1–3 also **PASS**
  (Krawczyk ‖I−CJ‖ 3.007×10⁻⁹, α 6/6 overlap, 1288 k non-resonant, min gap 1.33704×10⁻⁵;
  `indep5u_idx0_result.json`); `verify_idx0_5body.py` gives **18/18**. Seventh certified
  unequal five-body orbit.
* `expansion_4body_5body/five_body_all7_indep/` — **unequal-mass planar five-body: independent
  20D/16D re-verification of stages 1–3 for all seven certified orbits** (`idx6`, `C4`, `idx0`,
  `idx1`, `idx2`, `idx3`, `idx5`) plus the combined report `RESULTS_5BODY_UNEQUAL.md` (§1–§32).
  The `indep5u_*` verifier is a self-contained 20D Cartesian `acb_series` Picard + 16D chart
  implementation that imports no producer module; all seven report `all_pass=true` (idx6 through
  `indep5u_idx6_summary.json`; `verify_all7_indep.py` gives **7/7 orbits PASS, 97/97 checks**).
  The idx0 artifacts sit in `five_body_idx0/`; the other six orbits' artifacts are here (C4:
  9 files incl. `setup_c4.py`·`cert_setup_c4.json`; idx1·idx2·idx3·idx5: 7 files each; idx6:
  7 files incl. the compare summary JSON).
  **Honest limitation:** C4 `fv=(1,1,1,1.4)` has stage-1 E-interval overlap **15/18** (the three
  non-overlapping gauge rows differ at the ~10⁻⁴⁸ rounding level, no effect on the verdict) and
  its stage-2 M16 width is ~10⁵× wider than the producer's 200-bit re-proof. Stage 4
  (naive/sharp det) remains producer C-engine output for all seven.

**Five-body unequal-mass — independent 20D/16D summary (7/7 ALL PASS)**

| orbit | fv=(m₁,m₂,m₃,m₄) | indep stage 1 ‖I−CJ‖ (producer) | ratio bound | new_r | indep stage 2 (α 6/6 · S margin · disk ratio) | indep stage 3 min gap (k) | stage 4 (producer) | verdict |
|---|---|---|---|---|---|---|---|---|
| idx6 | (2,1,1,1) | 8.07e-6 (0.155) | 1.04e-5 | 5.21e-27 | 6/6 · 0.9999999970 · 1.07e8 | 1.49444e-5 ((−2,−1,1,0,0,0)) | PASS (naive det) | indep 1–3 PASS |
| C4 | (1,1,1,1.4) | 5.659e-9 (3.058e-6) | 5.659e-9 | 2.830e-30 | 6/6 · 0.9999999913 · 4.41e7 | 2.04181e-6 ((−1,−2,1,0,0,0)) | PASS (sharp det; naive INCONCLUSIVE) | indep 1–3 PASS |
| idx2 | (1,1,0.5,1) | 8.648e-9 (0.05640) | 4.730e-7 | 2.365e-28 | 6/6 · 0.9999999977 · 8.16e7 | 2.45204e-5 ((−2,1,0,0,0,0)) | PASS (naive+sharp det) | indep 1–3 PASS |
| idx3 | (1,1,0.7,1) | 3.544e-8 (0.1093) | 7.171e-7 | 3.586e-28 | 6/6 · 0.9999999953 · 7.41e7 | 1.14782e-5 ((−1,−2,1,0,0,0)) | PASS (naive+sharp det) | indep 1–3 PASS |
| idx1 | (1,0.5,1,1) | 2.293e-9 (0.05143) | 1.129e-6 | 5.643e-28 | 6/6 · 0.9999999936 · 5.26e7 | 2.27251e-5 ((−1,0,0,0,0,0)) | PASS (naive+sharp det) | indep 1–3 PASS |
| idx5 | (1,1,1,2) | 1.353e-8 (0.07849) | 7.322e-7 | 3.661e-28 | 6/6 · 0.9999999978 · 7.87e7 | 8.71426e-6 ((−1,2,−1,0,0,0)) | PASS (naive+sharp det) | indep 1–3 PASS |
| idx0 | (0.6,1,1,1.6) | 3.007e-9 (0.0330) | 1.144e-6 | 5.718e-28 | 6/6 · 0.9999999991 · 6.18e7 | 1.33704e-5 ((−1,−1,1,0,0,0)) | PASS (naive+sharp det) | indep 1–3 PASS |

Common to the seven independent rows: box r=5×10⁻²² (stage 1) and r_box=1×10⁻³⁴ (stage 2),
K⊂int Z, E-interval overlap 18/18 with the producer (C4: **15/18** — three gauge rows at the
~10⁻⁴⁸ rounding level, §32.1), α-interval overlap 6/6 (mid diff ≤1.6×10⁻¹⁶; C4 ≤1.39×10⁻¹⁷),
1288 k-vectors non-resonant (0 resonances). `verify_all7_indep.py` gives **7/7 orbits PASS**.
See `expansion_4body_5body/README.md` §3 for the full notes and limitations.

These packs contain only certificate/stage JSON, the results note and the JSON audit scripts;
the producer engine source is not included. `SHA256SUMS` and `MD5SUMS` in the folder cover
every file. Same caveats as above: not peer reviewed, no priority claim, stage 4 is an
interval certificate of the computed segment rather than a proof of the nonlinear KAM theorem.

**Zenodo v2.0.0 (2026-12-26).** The package is published as Zenodo record 25643822 —
DOI [10.5281/zenodo.25643822](https://doi.org/10.5281/zenodo.25643822) (CC-BY-4.0, 6 files):
`expansion_4body_5body_v2.0.0.zip` (the 138-file `expansion_4body_5body/` tree packed as one
ZIP, 2,094,711 B; 6,212,568 B unpacked, SHA-256 `b4cee9a97452a5d5ec4e36a0d2646b89a1a354a91d8d28b8a677febe54764dcf`)
plus `RELEASE_NOTES_v2.0.0.md`, `ZENODO_v2.0.0_FILE_LIST.tsv` (138 rows),
`ZENODO_v2.0.0_METADATA.json`, `ZENODO_v2.0.0_DRAFT.md` and `ZENODO_v2.0.0_PREP.md`; each
file's MD5 matches the local staging. It follows v1.8.0 in the same concept DOI family
(10.5281/zenodo.25593996) and supersedes the locally staged, unpublished v1.9.0 snapshot.

---

## Status, 19 December 2026

* **v1.0.0–v1.0.2 (Zenodo DOI):** row 6 certificate with the figure-eight regression, two
  separately written verifiers. Contents of this directory down to `SHA256SUMS`.
* **Batch pipeline (this commit):** `batch_prove.py` certifies any catalogue row in four
  stages and writes `batch_results/HHT_rowNNN.json`. Batches 1–19 hold four-stage
  certificates for **110 catalogue rows** (the 109 batch rows plus row 6 of the earlier
  release). Two of the 110 already have published proofs — the figure-eight row 1 and, from
  batch 6, the Moth II row 4 — so **107 are beyond the literature** (66 distinct orbits), and
  **106 of those have no published or conditional KAM result** (row 2 is a cross-check against
  a public conditional value). No priority claim is made. The batch-19 bullet below carries the newest
  numbers; the per-batch bullets keep the totals they had when they ran. Batch 3 (15 December) ran nine more rows and closed
  seven: 212, 309, 308, 546, 240, 162, 163; rows 160 and 161 close ①–③ but not ④. Batch 4
  (15 December) ran five and closed four: **107, 191, 192, 261**; row 927 stopped at stage ①
  because the local chain deviation at link 27,341 (1.051e-30) exceeded the plan's 1e-30
  chain width. Batch 5 (15 December) closed **all four** rows it ran — **262, 926, 927 and
  195** — including 927, replanned at a chain width of 1e-29. That replanned chain is the
  same chain: 0 of its 27,597 step positions differ from the 1e-30 plan (only the link
  tolerance changed, not the arithmetic), so 927's certificate records `chain_width` 1e-29
  while the other 26 batch rows record 1e-30. Pairs reappear as expected: 191/192 (equal
  spectrum, `det D` differing by 35 %), 261/262 (0.3 %), 926/927 (24 %) — same return map,
  different section.
* **Batch 6 (15 December) — the 2018 linear-stability rows.** The 2018 paper of
  Dmitrasinovic, Hudomal, Shibayama and Sugita (*J. Phys. A* **51** 315101) prints
  Floquet exponents for 21 linearly stable orbits; 11 of them map onto catalogue rows. Batch 6
  took the six cheapest of those rows plus a retry of row 3, and closed two:
  **row 4 (Moth II, 2018 IVa.4.A) and row 196 (the Newton-scaled copy of row 195)**. Row 4 is
  an independent reproduction of a **published** result — Nguyen's Moth II KAM proof
  (Zenodo 24237402) certifies `det D ∈ [−89587, −82887]`, our certificate gives
  **[−87960.25, −84513.19]**, which lies inside it, and our separate twist verifier reads
  −86236.7175 against his high-precision −86236.716. Rows 8 (VIIb.7.A), 13 (VIIb.9.A) and
  16 (II.11.A bumblebee) close ①–③ and fail ④, as does row 3 after a retry. The failure is
  measured, not guessed: for these encounter orbits the degree-3 jet is enclosed with a median
  relative half-width of 1e+4 … 1e+5 (row 3: 1e+2), against 1e-9 … 1e-5 for every row whose ④
  closes, so `det D` cannot be signed. The retry on row 3 exhausted both available knobs: a
  chain width of 1e-33 reproduces the 1e-30 plan bit for bit (3 386 of 3 386 step entries
  equal), and a Krawczyk box of 1e-42 is refused by the Krawczyk test itself, 1e-37 being the
  tightest box this engine accepts. Row 313 stopped at ① (chain link 139, deviation
  1.043e-30 > 1e-30) and row 32 was not rebuilt; both were batch-7 work.
* **Batch 7 (15 December) — the chain-width rows, the 2018 rows, and the pool.** Four rows ran
  2-lane and two closed all four stages: **row 313** (the batch-6 ① failure, replanned at a chain
  width of 1e-29 — 312 crossings, 16,580 steps, `det D = [−140452259.07, −140448115.69]`) and
  **row 353** (the pool candidate with the widest spectrum margin, 0.235 — 330 crossings,
  17,622 steps, `det D = [−806286443.47, −805966959.56]`). Rows 313, 32 and 17 all refused ① at a
  chain width of 1e-30 with local deviations of 1.01e-30 … 1.06e-30, and in every case the
  replanned 1e-29 chain is **the same chain** — 0 of 16,580, 0 of 10,867 and 0 of 9,244 step
  entries differ, so only the link tolerance changed. Rows 32 (2018 II.17.B, Broucke) and 17
  (2018 VIIa.11.A) close ①–③ and fail ④ as the encounter-orbit rule predicts: their third-order
  jets are enclosed with relative half-widths of 2.2e+8 and 5.5e+7, and `det D` is symmetric at
  ±2.0e+32 and ±7.8e+33. Their stage-2 angles match the 2018 printed values to 1.4e-7 / 5.3e-6
  and 1.3e-5 / 9.3e-4, which takes the 2018 mapping to **10 of 11 rows** (row 21 remains).
  Because `verify.py` pins each cache to the SHA-256 of the plan file, a replan invalidates the
  cache: row 32's 10,867-step cache was rebuilt from scratch after its replan.
* **Batch 8 (15–16 December) — the fast engine, and the whole candidate pool.** This batch ran on
  `fast_engine/` (see below) instead of the delivered engine, with the plan chain width set to
  **1e-29 from the first step** so that no row could be replanned mid-flight (row 32's cache loss in
  batch 7 came from exactly that). Ten rows ran and **all ten closed all four stages**:
  **511, 71, 300, 405, 406, 352, 350, 351, 402, 401** — 175,865 contour steps in total, 3,222
  crossings, Krawczyk ratios 8.7e-09 … 2.6e-07 at a box radius of 1e-35, chain links ≤ 8.3e-31
  against the 1e-29 width. Their `det D` intervals are far from zero:
  [−5.5501e8, −5.5466e8] (405), [−3.6553e8, −3.6543e8] (406), [5.3573e7, 5.3648e7] (350),
  [4.1164e7, 4.1324e7] (351), [−1.0371e9, −1.0368e9] (352), [−1.8176e7, −1.8132e7] (511),
  [−4.2629e7, −4.2624e7] (300), [−4.0759e6, −4.0759e6] (71), [−8.5722e11, −8.5692e11] (402),
  [−1.3418e12, −1.3415e12] (401); rows 350/351 and 405/406 are the two pairs whose `det D` is
  **positive**, so the twist is taken in the other direction.
  Five new orbit families: 405/406, 350/351 and 401/402 are partner pairs with the same spectrum
  and `T·|E|^{3/2}` equal to 1e-16 (scaled copies), while 352 and 71 reproduce orbits whose partners
  (353 from batch 7, 72 from batch 2) were already certified — so the ten rows add five distinct
  orbits, and at the end of batch 8 the project held four-stage certificates for **42 catalogue
  rows** (41 batch rows plus row 6).
  **Row 21 (2018 IVc.12.B), the last unmapped 2018 row, did not finish and is not counted.** It was
  planned at 1e-29 from scratch and reached 13,400 steps, but the step collapses to h ≈ 1e-10 at
  t = 1.6402 (3 % of its published period T = 54.86): the state is 3.3e-7 from a complex-time
  singularity. A direct measurement at that state shows the limit is the analytic time tail, not the
  chain width — h = 1e-9 is refused and h = 1e-10 accepted for every width tried (1e-35, 1e-30,
  1e-29, 1e-27, 1e-25, 1e-22 and an exact point) — so widening the chain cannot help, and crossing
  this one encounter alone would need ~2e4 more steps (extrapolated from the measured h decay). The
  partial plan is kept in the work folder (not in git) and row 21 needs a regularised or adaptive
  chain, not a fixed-step one.
* **Batch 9 (16 December) — re-ranking the candidates, ten more rows.** The batch started on the
  rho-ranked list carried over from batch 8 and first ran row 154: it closes ①–③ and fails ④ with
  `det D` spanning [−4.2219688e13, +4.2219684e13]. The cause is not the jet — 154's median
  degree-3 relative half-width is 3.8e-10, as good as any certified row — but the second pair of
  multipliers sitting 1.0e-8 from the parabolic boundary, where the twist divisor (2 − 2cos α₂)
  vanishes. Rows 155, 335 and 334 behave the same way (s₂ − 2 = −6.0e-10, 3.8e-7, −3.7e-7; all
  ①–③ PASS, ④ FAIL), and row 153 closes its chain only after a 1e-28 replan — bit-identical to the
  1e-29 plan, 0 of 11,556 step entries differ — and then refuses the Krawczyk test (defect 3.91e-3;
  ratios 9.85e+06 at r=1e-35, 9.85e+08 at 1e-37, 9.85e+09 at 1e-34, 9.85e+05 at 1e-33).
  Six further rows of that list (691, 690, 841, 842, 910, 911) were **not run**: the float screen puts
  their second pair already hyperbolic (s₂ − 2 = −2.0e-4 … −5.2e-5), so stage 2 cannot close; they are
  recorded as not judged, not as failures. The remaining time went to the 59-row pool re-ranked by
  spectrum margin (s₂ − 2 ≥ 1e-3, 2 − |s₁| ≥ 1e-2, order-4 gap ≥ 1e-4, Duet/88 minus), cheapest
  first, and **all ten rows that ran closed all four stages**: **68, 67, 125, 126, 124, 123, 200, 199,
  194, 193** — 112,963 contour steps, 2,088 crossings, Krawczyk ratios 1.6e-08 … 4.3e-06, chain links
  ≤ 5.3e-31, `det D` relative widths 2.7e-5 or tighter. Five new orbit families: 67/68 (the only pair
  with **positive** `det D`, T·|E|^{3/2} = 221.693526479372), 123/124 (314.064360499524), 125/126
  (314.065390007599), 193/194 (378.716577087928) and 199/200 (378.731995992494); at the end of batch 9
  the project held four-stage certificates for **52 catalogue rows** (51 batch rows plus row 6), 49 of
  them beyond the literature — **29 distinct orbits** after merging the scaled-copy pairs.
* **Batch 10 (16 December) — the recommended list, eight more rows, and a measured rule for ④.**
  Batch 9 recommended re-ranking by spectrum margin and taking the cheapest rows first; batch 10 ran the
  first ten of that list at a chain width of 1e-29 on `fast_engine` (four lanes, one worker each).
  **312, 358, 403, 404, 411, 412, 413 and 414 close all four stages** — 147,244 of the batch's
  177,505 contour steps and 2,730 of its 3,282 crossings, Krawczyk ratios 2.1e-08 … 2.6e-07,
  chain links ≤ 7.8e-31. All eight have negative
  `det D`: [−1.9016e8, −1.9014e8] (312), [−5.5665e8, −5.5481e8] (358), [−5.3389e9, −5.3383e9] (403),
  [−3.4958e9, −3.4956e9] (404), [−1.0173e7, −1.0133e7] (411), [−7.7390e6, −7.7371e6] (412),
  [−3.3452e9, −3.3396e9] (413), [−2.7329e9, −2.7302e9] (414). Row 312 is the scaled copy of 313, so the
  batch adds **four new orbits**: 358/359, 403/404, 411/412 and 413/414.
  **Rows 151 and 359 close ①–③ and fail ④**, and they are the first case in this project where the
  outcome of ④ separates two scaled copies of one orbit. 359 and 358 have the same s₁, s₂ and order-4
  gaps to ten digits and the same `T·|E|^{3/2}`, but 358's degree-3 jet is enclosed with a median
  relative half-width of 7.8e-11 against **3.55e-7** for 359, so 358's `det D` interval is
  [−5.5665e8, −5.5481e8] while 359's is [−7.3811e9, +6.4777e9]. Row 151 has the widest margin of the two
  failures (8.7e-3) but a jet half-width of 1.6e-4 and `uniform_cubic_radius 0`. Across the ten rows the
  ratio (spectrum margin)/(median degree-3 half-width) is 2.0e6 … 3.0e8 for the eight that close and
  1.0e4 (359) and 54 (151) for the two that do not, so the empirical boundary lies between 1e4 and 2e5 —
  measured after the build, not available before it. The project now holds four-stage certificates for
  **60 catalogue rows** (59 batch rows plus row 6), **57 of them beyond the literature — 33 distinct
  orbits** after merging the 24 scaled-copy pairs.

* **Batch 11 (16 December) — the recommended list again, eight more rows, and the rule stage ④ actually
  obeys.** Batch 10 recommended taking the cheapest rows whose spectrum margin is at least 1e-2; batch 11
  ran the first twelve of that list at a chain width of 1e-29 on `fast_engine` (four single-worker lanes,
  the long row 507 finished on two workers): **201,234 contour steps in 4 h 23 min**.
  **7, 349, 348, 324, 426, 510, 508 and 507 close all four stages** — 139,717 steps, 2,544 crossings,
  Krawczyk ratios 1.5e-08 … 3.2e-07, chain links ≤ 2.9e-31. All eight have negative `det D`:
  [−6.219639e6, −6.219639e6] (7), [−3.060423e10, −3.059176e10] (349), [−4.628956e10, −4.628939e10] (348),
  [−2.786233e8, −2.514292e8] (324), [−4.857840e7, −4.856814e7] (426), [−1.853268e7, −1.852333e7] (510),
  [−1.412215e8, −1.411813e8] (508), [−8.28420e7, −8.28246e7] (507). Row 7 is the scaled copy of row 6 and
  row 510 of 511, so batch 11 adds **five new orbits**: 348/349, 324, 426, 507 and 508 (323, the copy of
  324, stops at ④).
  **Rows 54, 91, 323 and 321 close ①–③ and fail ④.** The cause is the enclosure, not the orbit: their
  `det D` intervals contain zero — ±5.4248e29 (54), ±7.9495e25 (91) and ±1.0419e15 (321) are exactly
  symmetric, 323 is [−4.3385e9, +3.5041e9]. **The quantity that separates the two groups is the relative
  width of that enclosure**: 4.4e-9 … 0.103 for the eight certified rows against 18.8 (323), 2.5e7 (321)
  and a zero-centred interval with no ratio at all (54, 91) — two orders of magnitude or more apart. The
  spectrum margin does not predict ④: row 426 passes with the smallest margin of the batch (0.0246) while
  323 and its scaled copy 324 split at an identical margin of 0.563, and the degree-3 jet column alone does
  not either (323 sits at 1.57e-6, between certified 508 at 1.01e-6 and 349 at 9.3e-7). Rows 54 and 91 are
  both `Intermediate_Moth` orbits with ρ = 0.010–0.012, just above the screening threshold; that low ρ is
  the cause is a hypothesis, not a measurement. At that point the project held four-stage certificates for
  68 catalogue rows (67 batch rows plus row 6), 65 of them beyond the literature.

* **Batch 12 (16–17 December) — stage ④ is now predicted *before* it runs, and the prediction held
  8 of 8.** The batch-11 recommendation asked for the ten cheapest rows with a spectrum margin of at
  least 1e-2; this session ran the first three pairs and then two more rows at a chain width of 1e-29
  on `fast_engine` (four single-worker lanes, the tail rows on two workers): **176,321 contour steps in
  3 h 50 min, 767 steps/min, the same per-step cost as batch 11**. 486 and 487 were not started — see
  the last sentence. **642, 643, 444, 590 and 591 close all four stages** (113,319 steps, 2,052
  crossings, Krawczyk ratios 2.6e-08 … 4.5e-06, chain links ≤ 8.3e-31; four of the five have positive
  `det D` and 444 negative:
  [8.5147e9, 8.6039e9] (642), [5.6007e9, 5.6040e9] (643), [−2.967583e11, −2.963881e11] (444),
  [4.4204e7, 4.4673e7] (590), [3.2298e7, 3.3781e7] (591)). Rows 642/643 and 590/591 are scaled copies,
  and 444's partner 443 stops at ④, so batch 12 adds **three new orbits**: 642/643, 590/591 and 444.
  **Rows 441, 442 and 443 close ①–③ and stop at ④** because their `det D` enclosure straddles zero:
  [−3.6914e26, +3.6914e26], [−7.9542e17, +7.2002e17] and [−3.7802e22, +3.7802e22].
  The stage order is now `plan → build → verify → finish → events`, so the relative width of that
  enclosure is written to `work/rowNNN/detwidth.json` and `logs/finish.log` **before the syzygy stage
  runs**. It read 1.25e-03, 1.06e-02, 4.49e-02, 1.04e-02 and 5.97e-04 for the five certified rows and
  "interval contains zero" for the three that stop, i.e. **the 1e-1 threshold called all eight rows
  correctly in advance**. The spectrum margin failed again: 642/643 pass at 0.617, 441/442 stop at
  0.221 and **443/444 split at 0.031** — the third scaled-copy pair (after 358/359 and 323/324) whose
  two calculations disagree at stage ④, here because the enclosures are ±3.78e22 against
  [−2.97e11, −2.96e11]. The project now holds four-stage certificates for **73 catalogue rows**
  (72 batch rows plus row 6), **70 of them beyond the literature — 41 distinct orbits**. 486 and 487
  (21,156 and 21,109 steps, margin 0.020) were left to batch 13: eight rows took 3 h 50 min
  (767 steps/min, the same per-step cost as batch 11), so a ten-row batch is about 4 h 45 min, and
  stage ① (ten rows, one hour) plus the documentation pushes it past the six-hour session envelope.
* **Batch 13 (17 December) — eight rows, 185,178 steps in 4 h 07 min, five certified and three
  stopped at stage ④; the pre-recorded `det D` screen missed twice and that is the finding.**
  The batch-12 recommendation's first four pairs were run as they stood (486/487, 728/729, 544/545,
  688/689) at a chain width of 1e-29 on `fast_engine`, four single-worker lanes with the tail rows on two
  workers: **185,178 contour steps in 4 h 07 min, 753 steps/min**, the same per-step cost as batches
  11 (765) and 12 (767). **545, 688, 689, 728 and 729 close all four stages** (120,154 steps, 2,202
  crossings, Krawczyk ratios 1.2e-07 … 3.1e-05, chain links ≤ 1.0e-30; all five have negative `det D`:
  [−2.4791e9, −2.4670e9] (545), [−6.5688e9, −6.3615e9] (688), [−4.4650e9, −4.4597e9] (689),
  [−4.4183e14, −3.3643e14] (728), [−4.4961e14, −3.2856e14] (729)). 688/689 and 728/729 are scaled
  copies that **both** certify, and 544 stops at ④, so the batch adds **three new orbits**: 545,
  688/689 and 728/729. **Rows 486, 487 and 544 close ①–③ and stop at ④** because their `det D`
  enclosure straddles zero (±1.5929e46, ±2.9692e17 and [−3.9460e10, +3.4346e10]). The `det D` relative
  width, written before the syzygy stage as in batch 12, called seven of the eight outcomes and
  **missed two**: 728 was tagged "FAIL expected" at 0.271 and 729 at 0.311, and both passed 32/32.
  With every earlier observation that makes the certified range 4.4e-09 … 0.311 against stops at
  18.8, 2.5e7 or a zero-centred interval, so **the 1e-1 threshold is conservative, and only a
  zero-centred enclosure is a sharp pre-recorded stop signal** — the next batches record the width and
  read "zero inside = fail expected" instead of a threshold. The spectrum margin again has no signal:
  728/729 pass at 0.0781, 544/545 split at 1.157 (the fourth scaled copy to split at ④), 486/487 both
  stop at 0.0195. One row deserves its own note: **486 passed ① with a Krawczyk ratio of 0.785**, the
  largest in the whole catalogue (the five batch-13 certified rows sit at 1.2e-07 … 3.1e-05), so its
  stage ① is a marginal pass even though its stage ④ is the one that stopped. The project now holds
  four-stage certificates for **78 catalogue rows** (77 batch rows plus row 6), **75 of them beyond the
  literature — 44 distinct orbits**. The 9th candidate, 624 (23,938 steps), was left out: eight rows plus
  it is 209k steps, past the six-hour session envelope.
* **Batch 14 (17 December) — eight rows, 203,233 steps in 4 h 31 min, seven certified and one
  stopped at stage ④; the threshold-free pre-record calls 8 of 8.**
  The batch-13 recommendation's eight rows were run as they stood (624, 811, 808, 804, 803, 685,
  684, 687) at a chain width of 1e-29 on `fast_engine`, four single-worker lanes:
  **203,233 contour steps in 4 h 31 min, 750 steps/min**, the same per-step cost as batches
  11–13 (765, 767, 753). **684, 685, 687, 803, 804, 808 and 811 close all four stages**
  (179,409 steps, 3,228 crossings, Krawczyk ratios 3.5e-08 … 2.1e-06, chain links ≤ 1.7e-30).
  `det D`: 684 [−6.3823e9, −6.1835e9], 685 [−4.0004e9, −3.8478e9], 687 [−2.7791e10, −2.7782e10],
  808 [−2.4101e8, −2.3899e8] and 811 [−1.5529e7, −1.5170e7] are negative; **803 [+5.6804e9, +5.9066e9]
  and 804 [+1.0975e7, +1.3254e7] are positive**. 684/685 are a scaled copy pair and both certify;
  687's copy 686 was not run, and 803, 804, 808, 811 are singletons — **six new orbits**. **Row 624
  closes ①–③ and stops at ④** because its `det D` enclosure straddles zero (±1.0694e19).
  This batch recorded the relative width of the `det D` enclosure right after `finish` with **no
  threshold — "zero inside = fail expected, otherwise record the number"** — and it called **8 of
  8**: 624 is the only interval containing zero; the other seven have relative widths 3.5e-4 … 0.188
  (804 at 0.188, the widest certified value after batch 13's 729 at 0.311; 811 at 0.0234) and all
  certify. The degree-3 jet column points the same way here: 624's median relative half-width is
  2.9e-4 against 7.0e-08 … 1.9e-05 for the seven certified rows, and the ratio (spectrum margin)/
  (median degree-3 half-width) is 65 for 624 against 3.3e+04 … 6.2e+06 for the certified seven
  (batch 10's boundary sits between 1e4 and 2e5). The project now holds four-stage certificates for
  **85 catalogue rows** (84 batch rows plus row 6), **82 of them beyond the literature — 50
  distinct orbits**.
* **Batch 15 (17 December) — seven of eight scheduled rows, 186,731 steps in 5 h 10 min, six
  certified and one stopped at stage ④; row 723 was planned but not built.**
  Rows 802, 864, 865, 959, 958, 686 and 698 were run at a chain width of 1e-29 on `fast_engine`
  (four single-worker lanes, then one lane with four workers for the tail): **802, 864, 865,
  958, 686 and 698 close all four stages** (159,408 steps, 2,868 crossings, Krawczyk ratios
  1.0e-07 … 4.5e-06, chain links ≤ 1.2e-30). `det D`: **802 [+6.3339e6, +6.4675e6] is
  positive**; 864 [−1.7014e9, −1.6990e9], 865 [−1.6974e9, −1.6971e9], 958 [−1.1467e8,
  −1.1320e8], 686 [−4.4634e10, −4.4316e10] and 698 [−4.0457e10, −3.8740e10] are negative.
  **Row 959 closes ①–③ and stops at ④**: its `det D` is [−2.825e8, +9.840e7], which contains
  zero (relative width 4.14). The threshold-free pre-record again called **7 of 7** — the six
  certified rows have relative widths 2.1e-4 … 4.3e-2. Three structural notes: **864/865 are a
  scaled copy pair and both certify**; **958 is 959's scaled copy and their verdicts split** —
  the fourth copy pair to split at stage ④ (358/359, 323/324, 443/444), with the two degree-3
  jet widths 2.1e-06 against 4.4e-08; and **686 is batch-14 687's scaled copy** and closes all
  four stages like 687, its `det D` midpoint 1.6× larger and its relative width 20× wider.
  Row 723 is planned (26,475 steps at 1e-29) and carried to batch 16, **not judged**. Measured
  throughput swung inside this session from 400–680 steps/min to 1,300–1,540 steps/min on the
  same four vCPUs (load average fell from 3.4 to 1.5; the cause is not established), which is
  why seven rows ran and the eighth did not. The project now holds four-stage certificates for
  **91 catalogue rows** (90 batch rows plus row 6), **88 of them beyond the literature — 54
  distinct orbits**.
* **Batch 16 (17–18 December) — all eight scheduled rows judged, 213,485 steps in 5 h 19 min, seven
  certified and one stopped at stage ④; the row carried over from batch 15 closes.**
  Rows 723 (planned in batch 15), 724, 955, 862, 863, 908, 909 and 236 ran at a chain width of 1e-29 on
  `fast_engine`, one row at a time with four workers: **723, 724, 955, 862, 863, 908 and 909 close all
  four stages** (189,668 steps, 3,420 crossings, Krawczyk ratios 3.2e-08 … 1.07e-06, chain links
  ≤ 1.1e-30). `det D`: 723 [−1.3188e10, −1.3129e10], 724 [−1.4432e10, −1.1882e10], 955 [−1.4130e8,
  −1.3962e8], 862 [−1.2205e9, −1.2168e9] and 863 [−1.2220e9, −1.2133e9] are negative, while **908
  [+3.5011e8, +3.5793e8] and 909 [+3.4976e8, +3.6087e8] are positive** — the only positive pair of the
  batch. **Row 236 closes ①–③ and stops at ④**: det D [−9.925e18, +9.925e18] contains zero (relative
  width 4.4e+06) at a degree-3 jet median of 4.8e-01, i.e. the encounter mode measured in batch 6. The
  threshold-free pre-record again called **8 of 8** (the seven certified widths run 3.05e-3 … 0.194).
  Three scaled copy pairs ran and **all three certified both rows**: 723/724 share s to 16 digits and
  their det D midpoints are both −1.316e10 while the widths are 4.53e-3 against 0.194 (43×); 862/863 are
  3.05e-3 against 7.15e-3 (2.3×) and 908/909 are 2.21e-2 against 3.13e-2 (1.4×) — the 686/687 observation
  of batch 15, three more times. Throughput swung 680–1,320 steps/min while only four of our processes
  ran and the host load average moved between 3.0 and 9.3 (batch 15's unexplained variation, §5.15,
  reproduced); six workers measured 752 steps/min against 900 for four. The project now holds four-stage
  certificates for **98 catalogue rows** (97 batch rows plus row 6), **95 of them beyond the literature —
  58 distinct orbits**.
* **Batch 17 (18 December) — eight more rows judged, 265,454 steps in 5 h 30 min, one certified and seven
  stopped at stage ④; a wide spectrum margin does not predict a closed `det D`.**
  Rows 954 and 879 (Figure8), 664/665 (Figure8 copy pair) and 283, 904/905 (copy pair), 856 (Intermediate
  Moth) ran at a chain width of 1e-29 on `fast_engine`, one row at a time with four workers. **Only 954
  closes all four stages** (28,303 steps, 516 crossings, Krawczyk ratio 4.5e-08, chain links ≤ 4.3e-31,
  `det D` [−1.9481e8, −1.9443e8], relative width 1.95e-03); it is a scaled copy of the batch-16 955 with the
  same s₁ −0.9649675659 and a `det D` enclosure 6.1× narrower. Every other row closes ①–③ and **stops at ④
  with a zero-straddling `det D`**: 879 [−3.7101e16, +3.7101e16], 664 [−2.4230e11, +2.2568e11], 665
  [−2.7589e11, +2.5926e11], 283 [−6.4928e14, +6.4928e14], 904 [−8.2569e19, +8.2569e19], 905 [−3.1661e22,
  +3.1661e22] and 856 [−6.0758e31, +6.0758e31]. The threshold-free pre-record called **8 of 8** once more.
  What this batch adds is the counter-example the ranking assumed away: spectrum margins of 0.63 (879) and
  0.53 (664/665) sit inside the range that certified in batches 14–16, and those three rows stop anyway,
  while 954 certifies at a margin of 1.04; the copy pair 664/665 stops **both** rows with enclosures of the
  same order, and 904/905 likewise (the fourth and fifth cases of copies agreeing in the ④ verdict since
  323/324). The four Intermediate Moth stops measure the encounter mode of batch 6's row 3 and batch 16's
  236 up to a jet median of 4.4e+05 (856). The project now holds four-stage certificates for **99 catalogue
  rows** (98 batch rows plus row 6), **96 of them beyond the literature — 58 distinct orbits** (954 is a
  copy of 955, so the distinct-orbit count does not move). Batch 17 also makes `batch/plan.py`'s
  checkpoint write atomic (`os.replace`): a killed call had truncated row 904's checkpoint three times and
  restarted its plan from step 0 each time. The chain arithmetic, the step search and the emitted plan are
  unchanged.
* **Batch 18 (18 December) — eight rows judged in 3 h 30 min, seven certified, and a copy pair that
  splits.** Rows 836 and 935 (the widest remaining spectrum margins), the copy pair 702/701, and the copy
  pairs 645/644 and 483/482 ran at a chain width of 1e-29 on `fast_engine` — four rows planned in parallel
  (10 min for 193,271 steps), then one build lane of four workers. **Seven of the eight close all four
  stages**: 935 (28,447 steps, 510 crossings, `det D` [−5.8083e8, −5.7989e8], relative width 1.61e-03), 836
  (28,352 steps, [+4.0332e8, +4.0724e8], 9.66e-03), 701 (25,404 steps, [−6.7885e12, −6.7368e12],
  7.65e-03), 644 (23,284 steps, 8.61e-03), 645 (22,748 steps, 2.93e-04), 482 (20,357 steps, 2.86e-04) and
  483 (20,298 steps, 3.87e-03) — 168,890 of the batch's 193,271 steps and 3,054 of its 3,504 crossings.
  Only **702 stops at ④** (`det D` ±4.3210e12). It is the Newton-scaled copy of certified 701: identical
  s₁, s₂ and order-4 gaps to ten digits, but its degree-3 jet is sealed with a median relative half-width
  of 9.9e-07 against 4.5e-08 for 701. That is the first pair where the *only* measured difference is the
  jet's sealing width, and the two other pairs of the batch (644/645 at 19× and 482/483 at 11×) certify
  **both** rows, so a copy pair is a controlled experiment on that width rather than a reproducibility
  test. The threshold-free pre-record called **8 of 8** (cumulative 35 of 35). The project now holds
  four-stage certificates for **106 catalogue rows** (105 batch rows plus row 6), **103 of them beyond the
  literature — 63 distinct orbits**. Independent verification: stage ④ closes **102 of 106** (row 644 joins
  10, 412 and 685 as undetermined — its verifier balls miss the delivered s and alpha enclosures by
  4.0e-20 and 8.6e-21 while its copy 645 passes), and stage ① closes 4 and refuses **102**, including all
  seven new rows (1e-29 chain breaks at steps 8,369–16,414, deviations 1.0069e-29–1.0420e-29). This batch
  also settles the ranking question in the other direction: spectrum margins of 0.0058 (482/483) certify
  while margins up to 1.34 stop in earlier batches, so the screening margin is neither necessary nor
  sufficient for ④.
* **Batch 19 (18 December) — the last six viable rows, and the 110-row pool closes.** Rows 929, 940,
  the copy pair 705/706 and the copy pair 249/250 — the last six unjudged rows of the screening's
  110-row viable pool — ran at a chain width of 1e-29 on `fast_engine`: planned in two parallel
  rounds (4 + 2 rows, 8 min for 134,654 steps), then one build lane of four workers (2 h 14 min).
  **Four are certified**: 929 (27,578 steps, 510 crossings, `det D` [−7.7052e8, −7.6397e8], relative
  width 8.54e-03), 940 (27,515, 510, [−8.4021e7, −8.2933e7], 1.30e-02), 705 (25,124, 450,
  [−1.3837e9, −1.3796e9], 2.96e-03) and 706 (24,218, 450, [−9.1893e8, −9.0971e8], 1.01e-02) —
  104,435 of the batch's 134,654 steps and 1,920 of its 2,472 crossings. Rows **249 and 250** are the
  scaled-copy pair of one Figure8 orbit (s₁ −1.9942807366, s₂ 1.9946498043, order-4 angle gap
  7.90e-04): both close stages ①–③ and both **stop at stage ④** with `det D` straddling zero —
  [−1.9825e14, +1.9386e14] for 249 and [−7.2619e15, +7.2588e15] for 250 — while their degree-3 jet
  widths differ 7.3× (6.5e-07 vs 4.8e-06). The other pair, 705/706, differs by 3.2× in jet width and
  3.4× in det D relative width and both certify. The threshold-free pre-record called **6 of 6**
  (cumulative 41 of 41). The project now holds four-stage certificates for **110 catalogue rows**
  (109 batch rows plus row 6), **107 of them beyond the literature — 66 distinct orbits**; the
  110-row viable pool is fully judged (90 certified, 20 stopped at ④). Independent verification:
  stage ④ closes **106 of 110** (rows 10, 412, 685, 644 undetermined) — all four new rows pass
  32/32 — and stage ① closes 4 and refuses **106**, including all four new rows (1e-29 chain breaks
  at steps 8,836–11,689, deviations 1.0055e-29–1.0260e-29). No priority claim is made.
* **Independent stage-① re-check finished (19 December): 110 of 110 orbits pass.** The separate
  235-bit verifier `batch/independent_batch.py` was redesigned (v2-2026-12-18: the variational
  equation uses the tube-free polynomial Jacobian `A₀ = h Df(P(z))` with tangent degree D=45, the
  chain is kept in a re-centred frame `x = mc + W·uc` with Ball arithmetic, and the tube/P dual
  Jacobian evaluation is merged into one pass, bit-identical in output) and re-ran all 110
  certified orbits. The delivered 1e-35 Krawczyk box and 1e-29 chain tolerance are unchanged and
  no test was weakened (every row: `box_radius_multiplier` 1, `chain_tolerance` 1e-29): **110 pass,
  0 refused, 0 unrun**, 2,001,316 steps in total. Largest contraction **3.344e-24** (row 358,
  minimum 2.656e-30 at row 4); largest peak deviation **1.9076e-30** (row 698, inside the 1e-35
  box within 1e5×); largest K_distance **5.72e-44** (row 4). Stage ④ stays at **106 of 110**
  (rows 10, 412, 685, 644 undetermined). The earlier 106 stage-① refusals came from that
  verifier's own arithmetic (tube-inflated variational Jacobian, tangent degree 27), not from the
  orbits, and are superseded (`batch_results/INDEPENDENT_CHECK.json`,
  `out/BATCH_CERTIFICATION_PROGRESS.md` §6.18).
* **`fast_engine/` — the same arithmetic, 1.8–2× faster.** `fast_engine/` is a copy of the delivered
  pipeline with the spatial jet recursion (`fixed`) and the time recursion (`Series`) rewritten
  against the same FLINT 3.6.0 `arb`/`acb` C API that python-flint itself uses, plus a binary local-jet
  cache. It is documented, with its A/B measurements, in `fast_engine/BENCHMARK.md`; the delivered
  engine is untouched (`SHA256SUMS` verifies) and the batch stage drivers in `batch/` are unchanged —
  only the `kam` package on `PYTHONPATH` moves (`batch_prove.py --engine fast`, new in this commit).
  Equivalence evidence: `tests/test_equiv.py` re-run today reports 0 mismatches between the C core
  and the Python reference at every degree, the plan file is byte-identical, and the untouched
  delivered verifiers accept the caches. Measured in this batch: planning 0.0115 s/step (row 511,
  21,173 steps, 242.6 s) against 0.0199 s/step for the delivered engine on row 1 in `BENCHMARK.md`,
  and 0.09–0.11 s/step per lane for the jet cache with 2 workers.
* **Independent double check of every certified orbit (15–17 December):** two verifiers that
  import no producer code were run over all **73** rows, batches 6–12 included
  (`batch_results/INDEPENDENT_CHECK.json`).
  Stage ④ (the delivered `verify_twist.py`, unmodified) closes **71 of 73**; row 10 stays undetermined
  (§ below) and **row 412 fails two containment checks** — the verifier's own s and α balls, of width
  1.5e-18, narrowly miss the delivered values although both centres agree to 1e-16, and its scaled-copy
  partner 411 passes 32/32 with the same delivered data, while every D-component, `det D` and Krein sign
  check passes for 412 as well. For row 10 the `det D`
  interval straddles zero and stays undetermined; re-running the same verifier with its
  precision constant at 512 bit returns the same interval to 2e-4, so the gap is the
  conditioning of the delivered jet boxes rather than the arithmetic, while its second
  readout — the averaged-quartic Hessian — fixes `det D` negative and overlapping the
  certificate). Stage ① (a separate 235-bit
  fixed-point existence verifier) closes **4 of 73** (rows 1, 6, 7, 11), **refuses 64** and leaves
  5 of the batch-10 rows **not run** (their 235-bit generation did not finish inside the session
  budget; checkpoints kept, not counted as passes), recording for each refusal the ratio of its
  own Krawczyk enclosure to the delivered 10⁻³⁵ box
  (1.08 … 2.3×10⁹) and the chain tolerance it used. The two long batch-5 rows (926, 927)
  close that verifier's chain only at 1e-22 — one decade looser and its own Gronwall test
  breaks — and then refuse the Krawczyk test, so they are recorded as refusals with that
  tolerance. Batch-7 row 313 closes its chain only at 1e-25 — at 1e-29, 1e-28 and 1e-27 the
  chain itself refuses, at links 9,619 (1.0206e-29), 16,414 (1.0046e-28) and 16,484
  (1.0587e-27) — and then refuses the Krawczyk test by 6.2e+8; row 353 closes its chain at
  1e-25 and then refuses Krawczyk by 2.3e+9 (its chain was not retried below 1e-25: those
  attempts were cut by the run budget, so 1e-25 is the narrowest tolerance actually tried,
  not the narrowest that would close). Both are recorded as refusals with that tolerance.
  **Batch 9: all ten new rows pass ④ (32/32 checks each) and all ten are refused by ①** — the
  chains close at 1e-27 (123 and 124 at the auto-raised 1e-28) and the Krawczyk test then refuses
  with enclosure-to-box ratios of 5.36e+02 (67), 7.51e+02 (68), 1.05e+05 (194), 1.89e+05 (126),
  1.70e+06 (200), 4.94e+06 (125), 9.33e+06 (193), 2.71e+07 (199), 7.31e+07 (124) and 1.53e+08 (123).
  **Batch 10: seven of the eight new rows pass ④ (32/32 checks each; row 412 fails the two
  containment checks described above) and three of the eight are refused by ①** — seeded at the
  1e-27 chain tolerance the batch-9 rows closed at, rows 312 (2.17e+08), 358 (2.79e+10) and 414
  (9.71e+08) close their chains and then refuse the Krawczyk test, while 403, 404, 411, 412 and 413
  are **not run** (the 235-bit generation of 17 000–19 500 steps needs about 180 s per row before
  the Krawczyk stage).
  **Batch 12: all five new rows pass ④ 32/32 and all ten rows asked of stage ① are refused** — the
  five batch-11 rows left not run (348, 426, 510, 508, 507) plus the five new ones (642, 643, 444, 590,
  591), generated with four workers here. Every one of them breaks the 1e-29 chain between 8,415 and
  16,519 steps with a deviation of 1.005e-29 … 1.085e-29, i.e. 0.3–8.5 % over the tolerance; where the
  ladder was continued the chain closes at 1e-26 (426, 508) or 1e-23 (348, 510) and the verifier's own
  Krawczyk enclosure is then 1.8e+08 … 5.4e+08 times its box, while 507's chain still breaks at 1e-26
  (step 16,527, 1.0315e-26). Stage ④ stands at **71 of 73**; stage ① at **4 of 73**, with 64 recorded
  refusals and five rows (403, 404, 411, 412, 413) still not run.
  **Batch 13: all five new rows pass ④ 32/32, and stage ① finally has no unrun rows** — the five
  batch-10 rows that were left not run (403, 404, 411, 412, 413) were generated here together with the
  five new certified rows (545, 688, 689, 728, 729). All ten break the 1e-29 chain between 8,424 and
  16,416 steps with a deviation of 1.0059e-29 … 1.0668e-29 (0.6–6.7 % over the tolerance): the 403/404/
  411/412/413 group at steps 8,424 / 12,998 / 10,121 / 16,416 / 14,577 and the new five at 14,898 /
  9,003 / 12,805 / 11,905 / 11,906. Stage ④ now stands at **76 of 78** (rows 10 and 412 undetermined);
  stage ① at **4 of 78**, with 74 recorded refusals and **no row left unrun**.
  **Batch 14: six of the seven new certified rows pass ④ 32/32 and row 685 is 30/32** — its scaled
  copy 684 passes with the same s and α, and the verifier's own s/α interval misses the delivered
  value by a hair, so the two containment checks fail while the D, det D and Krein checks pass (the
  same boundary case as row 412). Stage ④ now stands at **82 of 85** (rows 10, 412, 685
  undetermined); stage ① at **4 of 85**, with 81 recorded refusals and **no row left unrun** — the
  seven new rows break the 1e-29 chain at steps 8,473 … 14,636 with deviations 1.0022e-29 …
  1.0457e-29.
  **Batch 15: all six new certified rows pass ④ 32/32**, and stage ④ now stands at **88 of 91**
  (rows 10, 412, 685 undetermined); stage ① at **4 of 91**, with 87 recorded refusals and **no row
  left unrun** — the six new rows break the 1e-29 chain at steps 8,771 … 12,564 with deviations
  1.0203e-29 … 1.0499e-29.
  **Batch 16: all seven new certified rows pass ④ 32/32**, and stage ④ now stands at **95 of 98**
  (rows 10, 412, 685 undetermined); stage ① at **4 of 98**, with 94 recorded refusals and **no
  row left unrun** — the seven new rows break the 1e-29 chain at steps 8,347 … 14,751 with
  deviations 1.0010e-29 … 1.0774e-29 (the copy pair 862/863 breaks two steps apart, 8,347 and
  8,349). Row 236 stops at ④ and is not certified, so it enters neither tally.
  **Batch 17: one new certified row (954) passes ④ 32/32**, and stage ④ stood at **96 of 99** at that
  point (rows 10, 412, 685 undetermined); stage ① at **4 of 99**, with 95 recorded refusals
  and **no row left unrun** — 954 breaks the 1e-29 chain at step 16,426 with deviation 1.0208e-29,
  the same accumulated 235-bit rounding as every batch 8–16 row, while its producer certificate
  closes the orbit at a Krawczyk ratio of 4.5e-08 at the 1e-35 box. The seven batch-17 rows that
  stop at ④ (879, 664, 665, 283, 904, 905, 856) are not certified and enter neither tally.
  **Batch 18: six of the seven new certified rows pass ④ 32/32 and row 644 stops at 30/32** on two
  containment checks (4.0e-20 and 8.6e-21 at the boundary, while its copy 645 passes), so stage ④
  stood at **102 of 106** (rows 10, 412, 685, 644 undetermined); stage ① at **4 of 106**, with 102
  recorded refusals — all seven new rows break the 1e-29 chain at steps 8,369–16,414 with
  deviations 1.0069e-29–1.0420e-29. Row 702 stops at ④ and is not certified, so it enters neither
  tally.
  **Batch 19: all four new certified rows pass ④ 32/32**, and stage ④ now stands at **106 of 110**
  (rows 10, 412, 685, 644 undetermined); stage ① at **4 of 110**, with 106 recorded refusals and
  **no row left unrun** — 929, 940, 705 and 706 break the 1e-29 chain at steps 8,836, 10,110, 10,447
  and 11,689 with deviations 1.0241e-29, 1.0260e-29, 1.0170e-29 and 1.0055e-29. Rows 249 and 250
  stop at ④ and are not certified, so they enter neither tally.
  **Batch 11: all eight new rows pass ④ 32/32, and stage ① gains its fourth pass in the whole
  project.** The delivered `verify_twist.py` (unmodified) accepts 7, 349, 348, 324, 426, 510, 508 and
  507 in 17–21 ms each, so stage ④ stood at 66 of 68 orbits at that point with rows 10 and 412 still
  undetermined. Stage ① (the separate 235-bit verifier) closed **4**: row 7 passes at the
  default chain tolerance (2,247 steps, crossings 42, 157 s) — the fourth of the 68 orbits it has
  been asked about, after rows 1, 6 and 11 (311–2,737 steps). Rows 324 and 349 were driven to a recorded refusal: their chains close only at a
  tolerance of 1e-23 (accumulated deviations 1.0e-26 at step 16,448 and 1.0e-24 at 16,889), and at
  that width the verifier's own Krawczyk enclosure is 2.7e+10 and 6.7e+8 times the fixed 1e-35 box,
  while the producer certificates close the same orbits at ratios of 1.15e-6 and 3.16e-07. Rows 348,
  426, 510, 508 and 507 did not finish generating inside the session budget; their step checkpoints
  are kept and they are recorded as not run (`stage1_unrun`), never as passes.
  **Batch 8: all ten new rows pass ④ (32/32 checks each) and all ten are refused by ①.** The
  refusals are the batch-7 phenomenon one decade further out: on a 16,500–21,200-step chain this
  verifier's own accumulated rounding exceeds 1e-29, so the chain is retried at the decade above
  the deviation it reports — 350 and 352 close at 1e-26, 406 and 511 at 1e-25, 402 and 405 at
  1e-24, 401 at 1e-23, 300 at 1e-27 — and the Krawczyk test then refuses, with enclosure-to-box
  ratios of 5.34e+08 (350), 1.72e+09 (352), 1.83e+09 (406), 2.19e+09 (511), 1.46e+09 (300),
  3.68e+09 (402), 3.26e+10 (405) and 2.29e+11 (401). Row 71 refuses already at the delivered 1e-35
  box with a ratio of 172.1, its chain closing at the delivered 1e-29. Row 351's chain still refuses
  at 1e-26 (link 16,539, 1.0003e-26) and the retry above it was not run inside the run budget, so
  1e-26 is the narrowest tolerance actually tried — the same qualification as row 353 in batch 7.
  That ratio is a
  limit of this verifier's own accumulated chain width, not of the certificates, whose Krawczyk
  ratios at the same box are 10⁻¹³…10⁻² — but **it is not a pass and is not counted as one**.
* **Raised-precision rerun of the stage-① independent check (15 December):** the delivered
  single-orbit `independent.py` with two settings changed — working precision 235 → 400 bit
  and the trial tube in `path()` 1e−21 → 1e−27 (the tube is still verified by the same Gronwall
  check; no pass criterion changed) — was run on the ten batch-1/2 rows. It closes **7 of 10**:
  rows 10, 36, 37, 40, 41, 72, 105. Rows 2, 34 and 35 are still refused (row 2 by the Gronwall
  check at step 128, rows 34 and 35 by Krawczyk), so they remain engine-certified only. The
  batch-3, batch-4 and batch-5 rows (107, 162, 163, 191, 192, 195, 212, 240, 261, 262, 308,
  309, 546, 926, 927) have not been run at the raised setting. Together with the 235-bit passes
  of rows 1, 6 and 11, stage ① is independently closed for **10 of the 28 rows**. The
  certificates and their verdicts are unchanged.
* **Scaled copies.** Twenty-four pairs of rows are the same orbit up to the Newtonian scaling
  (identical s₁, s₂ and stage-③ gap; `T·|E|^{3/2}` agrees to 10 digits): 10/11, 34/35, 36/37,
  40/41, 162/163, 191/192, 308/309 from batches 1–3, 261/262 and 926/927 from batches 4–5
  (`T·|E|^{3/2}` = 443.36804395015747 and 785.0558662573644, equal to 1e−16), 195/196 from
  batch 6, 352/353 from batches 7–8 (508.042353817904), and 405/406 (535.749682477594),
  350/351 (508.042168085507) and 401/402 (535.747105214393) from batch 8, and 71/72 across
  batches 2 and 8 (221.693822709041), 67/68 (221.693526479372), 123/124 (314.064360499524),
  125/126 (314.065390007599), 193/194 (378.716577087928) and 199/200 (378.731995992494) from
  batch 9, and 312/313, 358/359, 403/404, 411/412 and 413/414 from batch 10 — each pair agrees to
  4e−16. The 57 counted rows are therefore **33 distinct orbits** (19 before batch 8, the five
  batch-8 families 405/406, 350/351, 401/402, 511 and 300, the five batch-9 families 67/68,
  123/124, 125/126, 193/194, 199/200, and the four batch-10 families 358/359, 403/404, 411/412 and
  413/414; rows 352, 71 and 312 add rows, not orbits).
* **Whole-catalogue float screening:** all 971 rows screened (`batch/screen_all.py`), twist
  indicators for the 389 rows with `ρ = r_min·|E| ≥ 0.01`, 110-row candidate pool. It
  predicts the stage-④ outcome of the nine batch-2 orbits correctly, including the two that
  fail (`batch_results/screening.json`).
* Report with every number, table and limitation: **`out/BATCH_CERTIFICATION_PROGRESS.md`**
  (Korean, 10 sections).
* `SHA256SUMS` is the manifest of the v1.0.0 package. Its 67 engine and data entries verify
  unchanged; the seven documentation/metadata files that the later commits revised (this
  README, `CITATION.cff`, `.zenodo.json`, `FINAL_ROW6_PROOF.md`, `VERIFICATION_LOCAL.md`,
  `docs/KO_SUMMARY.md`, `.gitignore`), and the files added after the package (batch pipeline,
  screening, certificates, report), are outside the unchanged set.

## Result — row 6 (v1.0.0 package, unchanged)

On a fixed energy section in the reduced (zero angular momentum) coordinates, the
same-orientation return map of the row 6 orbit has a fixed point that passes four
independent-enclosure tests:

| Stage | What is certified | Row 6 |
|---|---|---|
| ① existence, uniqueness | Krawczyk test with the correct residual derivative `DF = D𝒫 − I`, full interval image, strict inclusion | `‖CF‖_∞ < 1.167×10⁻⁴⁴`, `‖I − C·DF(X)‖_∞ < 1.274×10⁻²¹`, ratio `< 1.167×10⁻⁹`, box radius `≈10⁻³⁵` |
| ② linear stability | exact 4×4 symplectic return derivative; two simple multiplier pairs on the unit circle | `s₁ = −0.27757720052872943916 ± 5×10⁻²¹`, `s₂ = 1.08706253316245528999 ± 2×10⁻²¹`, Krein `(+1,−1)` |
| ③ non-resonance | all integer vectors of order 1–4, all 40 quadratic divisors | min `|k·α − n| > 0.024975252946755370725`; min divisor `> 0.281345267285379056842` |
| ④ twist | enclosed cubic Birkhoff normal form; torsion matrix `D` with `det D ≠ 0` | `D = [[−1707.811355, −3246.031111],[−3246.031111, −1100.629213]]`, **`det D ∈ [−8 657 050.913, −8 657 050.851]`** |

Stages ①–④ of that package are also checked by **separately written verifiers**:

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

## Batch pipeline — 73 orbits, four stages each

`batch_prove.py` generalises the v1.0.0 four-stage driver to any catalogue row. It imports
`kam/*.py` unchanged; only the row-specific tables of the delivered drivers (crossing
counts, syzygy words, regressions) are replaced by explicit per-orbit values. The time tail
is still the analytic `kam/tm_cauchy.py` inequality, never an extrapolation.

```bash
python3 batch_prove.py 212 --workers 4          # one orbit: plan → build → verify → events → finish
python3 batch_prove.py 2 --stage cert           # reassemble a certificate only
python3 batch/summarize.py                      # rebuild batch_results/BATCH_SUMMARY.json
```

Certified orbits (batches 1–14, 14–17 December 2026):

| row | region | batch | s₁ | s₂ | det D | crossings | steps |
|---|---|---|---|---|---|---|---|
| 1 | Figure-8 (regression control) | 1 | −0.5951933350 | 1.9971999642 | [−15.30307932, −15.30307932] | 6 | 311 |
| 2 | Moth I (conditional-value cross-check) | 1 | −1.9973984153 | 1.0821057672 | [−1230.1162, −1230.0610] | 16 | 1362 |
| 6 | Figure8 #2 (v1.0.0 release) | release | −0.2775772005 | 1.0870625332 | [−8657050.913, −8657050.851] | 42 | 2320 |
| 10 | Figure8 #4 | 1 | 0.8174695027 | 1.9669881027 | [−157691.14, −87296.10] | 48 | 2744 |
| 11 | Figure8 #5 | 2 | 0.8174695027 | 1.9669881027 | [−114981.02, −114980.96] | 48 | 2737 |
| 34 | Figure8 #7 | 2 | 1.8958682456 | 1.9861559049 | [−2.832771e8, −2.832758e8] | 102 | 5528 |
| 35 | Figure8 #8 | 2 | 1.8958682456 | 1.9861559049 | [−2.817496e8, −2.817490e8] | 102 | 5527 |
| 36 | Figure8 #9 | 1 | 1.8737748318 | 1.9878564821 | [−1.505298e7, −1.505298e7] | 102 | 5479 |
| 37 | Figure8 #10 | 2 | 1.8737748318 | 1.9878564821 | [−1.504355e7, −1.504354e7] | 102 | 5479 |
| 40 | Figure8 #13 | 1 | 1.9256215893 | 1.9997275907 | [−714903.118, −714903.002] | 102 | 5486 |
| 41 | Figure8 #14 | 2 | 1.9256215893 | 1.9997275907 | [−704287.9, −704285.1] | 102 | 5477 |
| 72 | Figure8 | 2 | 1.4891523447 | 1.9103351859 | [−3004150.9, −3004150.1] | 144 | 7628 |
| 105 | Figure8 | 2 | −1.5214349763 | −0.1861939657 | [−1.496824e7, −1.496820e7] | 186 | 10453 |
| 162 | Figure8 | 3 | −0.2148698447 | 1.3919169936 | [−8.722121e7, −8.711537e7] | 228 | 13237 |
| 163 | Figure8 | 3 | −0.2148698447 | 1.3919169936 | [−8.461560e7, −8.457573e7] | 228 | 13188 |
| 212 | Figure8 | 3 | −0.1531104329 | 0.1871409000 | [1.314371e6, 1.315306e6] | 258 | 14614 |
| 240 | Figure8 | 3 | 0.9687037240 | 1.3826898658 | [9.724546e5, 9.726907e5] | 270 | 14876 |
| 308 | Figure8 | 3 | −0.7034547031 | −0.2260487624 | [−5.540061e7, −5.530518e7] | 312 | 17234 |
| 309 | Figure8 | 3 | −0.7034547031 | −0.2260487624 | [−4.232306e7, −4.221803e7] | 312 | 16773 |
| 546 | Figure8 | 3 | −1.0321463592 | −0.7971701520 | [−1.633908e9, −1.633051e9] | 402 | 23683 |
| 107 | Figure8 | 4 | −1.2881270252 | 1.9789091064 | [−3680971.55, −3680906.66] | 186 | 10091 |
| 191 | Figure8 | 4 | 1.0428778849 | 1.8164344996 | [−3.846072507e11, −3.846064958e11] | 246 | 13868 |
| 192 | Figure8 | 4 | 1.0428778849 | 1.8164344996 | [−2.472424765e11, −2.472325997e11] | 246 | 13319 |
| 261 | Figure8 | 4 | −1.5032218667 | 1.7602060512 | [−1.328505443e9, −1.328439281e9] | 288 | 15538 |
| 195 | Figure8 | 5 | 1.0039239096 | 1.9112583951 | [−5.2656563e10, −5.2656482e10] | 246 | 13725 |
| 262 | Figure8 | 5 | −1.5032218667 | 1.7602060512 | [−1.3243702e9, −1.3243653e9] | 288 | 15535 |
| 926 | Figure8 | 5 | 0.0442377988 | 1.4502148626 | [−1.3836295e11, −1.3835746e11] | 510 | 28462 |
| 927 | Figure8 | 5 | 0.0442377988 | 1.4502148626 | [−1.0590066e11, −9.7065981e10] | 510 | 27597 |
| 4 | Moth II (2018 IVa.4.A; reproduces Nguyen's published proof) | 6 | 1.5533640390 | 1.6978110769 | [−87960.2496, −84513.1854] | 28 | 2233 |
| 196 | Figure8 (scaled copy of 195) | 6 | 1.0039239096 | 1.9112583951 | [−3.5035925e10, −3.5008018e10] | 246 | 13235 |
| 313 | Figure8 | 7 | 1.4466782063 | 1.8991106626 | [−1.404523e8, −1.404481e8] | 312 | 16580 |
| 353 | Figure8 | 7 | 0.0976637847 | 1.7652132721 | [−8.062864e8, −8.059670e8] | 330 | 17622 |
| 511 | Figure8 | 8 | 0.0254464819 | 1.7706500555 | [−1.817629e7, −1.813171e7] | 390 | 21173 |
| 71 | Figure8 | 8 | 1.4891523447 | 1.9103351859 | [−4.075914e6, −4.075866e6] | 144 | 7849 |
| 300 | Figure8 | 8 | 1.6489205850 | 1.9187674882 | [−4.262862e7, −4.262371e7] | 306 | 16463 |
| 405 | Figure8 | 8 | 1.5700407746 | 1.8832800296 | [−5.550060e8, −5.546643e8] | 348 | 19444 |
| 406 | Figure8 | 8 | 1.5700407746 | 1.8832800296 | [−3.655256e8, −3.654293e8] | 348 | 18739 |
| 352 | Figure8 | 8 | 0.0976637847 | 1.7652132721 | [−1.037058e9, −1.036804e9] | 330 | 18079 |
| 350 | Figure8 | 8 | 1.6884715795 | 1.9292467181 | [5.357307e7, 5.364754e7] | 330 | 18102 |
| 351 | Figure8 | 8 | 1.6884715795 | 1.9292467181 | [4.116365e7, 4.132410e7] | 330 | 17626 |
| 402 | Figure8 | 8 | −0.1810035779 | 1.9073752058 | [−8.572249e11, −8.569239e11] | 348 | 18818 |
| 401 | Figure8 | 8 | −0.1810035779 | 1.9073752058 | [−1.341766e12, −1.341466e12] | 348 | 19572 |
| 67 | Figure8 (68's partner) | 9 | 1.9468497468 | 1.9889900763 | **[+6.6375e5, +6.6376e5]** | 144 | 7857 |
| 68 | Figure8 (67's partner) | 9 | 1.9468497468 | 1.9889900763 | **[+4.8725e5, +4.8726e5]** | 144 | 7625 |
| 123 | Figure8 (124's partner) | 9 | 1.9581707629 | 1.9965294371 | [−3.9704e11, −3.9553e11] | 204 | 11068 |
| 124 | Figure8 (123's partner) | 9 | 1.9581707629 | 1.9965294371 | [−3.9414e11, −3.9381e11] | 204 | 11064 |
| 125 | Figure8 (126's partner) | 9 | 1.9083422478 | 1.9988341533 | [−3.6748e7, −3.6745e7] | 204 | 10988 |
| 126 | Figure8 (125's partner) | 9 | 1.9083422478 | 1.9988341533 | [−3.6624e7, −3.6624e7] | 204 | 10986 |
| 193 | Figure8 (194's partner) | 9 | 1.0956339618 | 1.9683696707 | [−1.5023e8, −1.5023e8] | 246 | 13770 |
| 194 | Figure8 (193's partner) | 9 | 1.0956339618 | 1.9683696707 | [−9.8921e7, −9.8916e7] | 246 | 13262 |
| 199 | Figure8 (200's partner) | 9 | 1.9832635912 | 1.9938333393 | [−6.2829e8, −6.2814e8] | 246 | 13326 |
| 200 | Figure8 (199's partner) | 9 | 1.9832635912 | 1.9938333393 | [−4.9604e8, −4.9603e8] | 246 | 13017 |
| 312 | Figure8 (313's partner) | 10 | 1.4466782063 | 1.8991106626 | [−1.9016e8, −1.9014e8] | 312 | 17058 |
| 358 | Figure8 (359's partner) | 10 | −0.7556826022 | 1.9963259328 | [−5.5665e8, −5.5481e8] | 330 | 17810 |
| 403 | Figure8 (404's partner) | 10 | 1.8543176627 | 1.9629715802 | [−5.3389e9, −5.3383e9] | 348 | 19494 |
| 404 | Figure8 (403's partner) | 10 | 1.8543176627 | 1.9629715802 | [−3.4958e9, −3.4956e9] | 348 | 18770 |
| 411 | Figure8 (412's partner) | 10 | 0.8699720400 | 1.9630886224 | [−1.0173e7, −1.0133e7] | 348 | 18796 |
| 412 | Figure8 (411's partner) | 10 | 0.8699720400 | 1.9630886224 | [−7.7390e6, −7.7371e6] | 348 | 18329 |
| 413 | Figure8 (414's partner) | 10 | 1.9884821024 | 1.9968306390 | [−3.3452e9, −3.3396e9] | 348 | 18670 |
| 414 | Figure8 (413's partner) | 10 | 1.9884821024 | 1.9968306390 | [−2.7329e9, −2.7302e9] | 348 | 18317 |
| 7 | Figure8 (copy of row 6) | 11 | −0.2775772005 | 1.0870625332 | [−6.219639e6, −6.219639e6] | 42 | 2247 |
| 349 | Figure8 (348's partner) | 11 | −1.3351515606 | 1.0096758905 | [−3.060423e10, −3.059176e10] | 330 | 17813 |
| 348 | Figure8 (349's partner) | 11 | −1.3351515606 | 1.0096758905 | [−4.628956e10, −4.628939e10] | 330 | 18491 |
| 324 | Figure8 (323's partner) | 11 | −1.4367025666 | 1.4191564261 | [−2.786233e8, −2.514292e8] | 318 | 17646 |
| 426 | Figure8 | 11 | 0.2141945430 | 1.9753838021 | [−4.857840e7, −4.856814e7] | 354 | 19371 |
| 510 | Figure8 (copy of 511) | 11 | 0.0254464819 | 1.7706500555 | [−1.853268e7, −1.852333e7] | 390 | 21225 |
| 508 | Figure8 | 11 | −0.9396274126 | 0.7547061955 | [−1.412215e8, −1.411813e8] | 390 | 21013 |
| 507 | Figure8 | 11 | −1.7406309120 | 0.5959631287 | [−8.28420e7, −8.28246e7] | 390 | 21911 |
| 642 | Figure8 (643's partner) | 12 | 0.4769075721 | 1.3831204796 | [+8.514704e9, +8.603927e9] | 432 | 24214 |
| 643 | Figure8 (642's partner) | 12 | 0.4769075721 | 1.3831204796 | [+5.600690e9, +5.604035e9] | 432 | 23314 |
| 444 | Figure8 (443's partner) | 12 | 0.0406159595 | 1.9688172662 | [−2.967583e11, −2.963881e11] | 360 | 20959 |
| 590 | Figure8 (591's partner) | 12 | 1.7517122357 | 1.9781519444 | [+4.420403e7, +4.467306e7] | 414 | 22756 |
| 591 | Figure8 (590's partner) | 12 | 1.7517122357 | 1.9781519444 | [+3.229769e7, +3.378069e7] | 414 | 22076 |
| 545 | Figure8 (544's partner) | 13 | −0.4196074291 | 0.8430565063 | [−2.479126e9, −2.466992e9] | 402 | 22886 |
| 688 | Figure8 (689's partner) | 13 | −0.9748742180 | 1.5560993240 | [−6.568840e9, −6.361490e9] | 444 | 24776 |
| 689 | Figure8 (688's partner) | 13 | −0.9748742180 | 1.5560993240 | [−4.465004e9, −4.459727e9] | 444 | 23869 |
| 728 | Figure8 (729's partner) | 13 | 1.6843602179 | 1.9219159302 | [−4.418312e14, −3.364307e14] | 456 | 24312 |
| 729 | Figure8 (728's partner) | 13 | 1.6843602179 | 1.9219159302 | [−4.496122e14, −3.285606e14] | 456 | 24311 |
| 684 | Figure8 (685's partner) | 14 | −0.2124429604 | 1.0671041275 | [−6.382281e9, −6.183464e9] | 444 | 26030 |
| 685 | Figure8 (684's partner) | 14 | −0.2124429604 | 1.0671041275 | [−4.000377e9, −3.847825e9] | 444 | 24868 |
| 687 | Figure8 (686's partner) | 14 | −0.5902614440 | 0.8345954966 | [−2.779129e10, −2.778150e10] | 444 | 24869 |
| 803 | Figure8 | 14 | −1.9329694643 | 1.9255265584 | [+5.680394e9, +5.906584e9] | 474 | 26711 |
| 804 | Figure8 | 14 | −1.6367171820 | 0.4294665993 | [+1.097487e7, +1.325365e7] | 474 | 25619 |
| 808 | Figure8 | 14 | 0.2477356345 | 1.5669015415 | [−2.410066e8, −2.389928e8] | 474 | 25778 |
| 811 | Figure8 | 14 | 1.9063912870 | 1.9803030119 | [−1.552868e7, −1.516953e7] | 474 | 25534 |
| 802 | Figure8 | 15 | −1.7622140095 | 1.9567440909 | [+6.333905e6, +6.467499e6] | 474 | 26842 |
| 864 | Figure8 (865's partner) | 15 | −0.2768056223 | 1.9397329820 | [−1.701389e9, −1.699028e9] | 492 | 26493 |
| 865 | Figure8 (864's partner) | 15 | −0.2768056223 | 1.9397329820 | [−1.697411e9, −1.697058e9] | 492 | 26491 |
| 958 | Figure8 (959's partner) | 15 | −1.8955233413 | 1.9349853030 | [−1.146711e8, −1.131965e8] | 516 | 27897 |
| 686 | Figure8 (687's partner) | 15 | −0.5902614440 | 0.8345954966 | [−4.463418e10, −4.431623e10] | 444 | 26034 |
| 698 | Figure8 | 15 | −1.8694019418 | 1.6910258692 | [−4.045681e10, −3.873999e10] | 450 | 25651 |
| 723 | Figure8 (724's partner) | 16 | −1.2037042996 | 1.6672296553 | [−1.318837e10, −1.312882e10] | 456 | 26475 |
| 724 | Figure8 (723's partner) | 16 | −1.2037042996 | 1.6672296553 | [−1.443152e10, −1.188233e10] | 456 | 26473 |
| 955 | Figure8 (954's partner) | 16 | −0.9649675659 | 0.2765075252 | [−1.412974e8, −1.396189e8] | 516 | 27455 |
| 862 | Figure8 (863's partner) | 16 | 0.9114470256 | 1.8049773774 | [−1.220481e9, −1.216762e9] | 492 | 27677 |
| 863 | Figure8 (862's partner) | 16 | 0.9114470256 | 1.8049773774 | [−1.222005e9, −1.213304e9] | 492 | 27675 |
| 908 | Figure8 (909's partner) | 16 | 0.1797901569 | 1.8822417542 | **[+3.501080e8, +3.579298e8]** | 504 | 26953 |
| 909 | Figure8 (908's partner) | 16 | 0.1797901569 | 1.8822417542 | **[+3.497598e8, +3.608691e8]** | 504 | 26960 |
| 954 | Figure8 (955's partner) | 17 | −0.9649675659 | 0.2765075252 | [−1.948096e8, −1.944295e8] | 516 | 28303 |

(Table lists all 98 certified batch orbits — row 1 included — plus row 6; row 1 is the published
Figure-8 value used as a regression, row 4 the reproduction of Nguyen's published Moth II proof, row 2 the
cross-check against a public conditional twist value `−1230.0886 ± 2.6×10⁻⁴`, which our
interval contains. Row 6 comes from the v1.0.0 package and is not repeated in `batch_results/`.)

Thirty-six orbits closed ①–③ but not ④, in seven measured modes:

* **near-parabolic second pair** (the twist divisor 2 − 2cos α₂ vanishes): rows 39 (s₂ = 2 −
  3×10⁻¹⁰), 38 (1.7×10⁻⁶), 154 (1.0×10⁻⁸), 155 (−6.0×10⁻¹⁰), 335 (3.8×10⁻⁷), 334 (−3.7×10⁻⁷).
  The four batch-9 rows have jets as good as any certified row (1.4e-10 … 2.2e-9) and still fail.
* **encounter jets and large cubic radii**: rows 3, 9, 8, 13, 16, 32 and 17 (degree-3 jet median
  relative half-widths 3e5, 5.5e6, 2.4e+5, 9.6e+4, 1.5e+4, 2.2e+8, 5.5e+7 → `det D` symmetric at
  ±10¹⁹ … 10³⁴) and 160·161 from batch 3 (spectrum margin 0.83 but uniform cubic radius 6.94 and 0.36).
* **the same mode without an encounter** (batch 10): row 151 (margin 8.7e-3, jet 1.6e-4,
  `uniform_cubic_radius 0`) and row 359 (margin 3.7e-3, jet 3.55e-7) — 359's scaled copy 358 has
  jet 7.8e-11 and closes, so ④ separates two copies of one orbit.
* **the relative width of the `det D` enclosure** (batch 11): rows 54 (jet 2.6e4, det D ±5.4248e29),
  91 (jet 7.5e3, ±7.9495e25), 321 (jet 2.0e-4, ±1.0419e15) and 323 (jet 1.57e-6, [−4.3385e9,
  +3.5041e9]). All four have spectrum margins of 0.215 … 1.308; 323 is the scaled copy of certified
  324 and splits from it at an identical margin. Against the eight certified rows of the batch
  (relative width 4.4e-9 … 0.103) these four sit at 18.8, 2.5e7, and at a zero-centred interval with
  no ratio at all — the one measurement that separates the two groups, and it is only available after
  `finish`.
* **a zero-centred enclosure with a large jet** (batch 14): row 624 (margin 0.0188, jet median
  2.9e-4, det D ±1.0694e19); its ratio (margin)/(jet) is 65, where all seven batch-14 certified
  rows sit at 3.3e+04 … 6.2e+06.
* **a zero-centred enclosure at a modest jet** (batch 15): row 959 (margin 0.0650, jet median
  2.1e-6, det D [−2.825e8, +9.840e7], relative width 4.14), while its scaled copy 958 certifies
  with [−1.1467e8, −1.1320e8]. Batch 15's certified rows run 2.1e-4 … 4.3e-2, and 698 certifies
  at the largest degree-3 jet of the batch (3.6e-5) — the (margin)/(jet) ratio there is 3.6e+03,
  below batch 10's measured boundary of 1e4 … 2e5.
* **a zero-centred enclosure with the largest jet yet measured** (batch 16): row 236 (Intermediate
  Moth, rmin 0.0193, margin 0.0271, jet median **4.8e-1**, det D ±9.925e18). The seven certified
  rows of the batch have jets 3.8e-8 … 3.2e-5 and det D relative widths 3.05e-3 … 0.194, three to
  six orders of magnitude below 236's jet.
* **a wide spectrum margin at a moderate jet** (batch 17, the batch that shows the ranking is not a
  predictor): rows 879 (Figure8, margin 0.631, jet median 8.2e-3, det D ±3.7101e16) and 664/665
  (margin 0.526, jet medians 2.3e-3 and 4.4e-3, det D ±2.4e11 and ±2.7e11) — all three sit inside
  the margin range that certified in batches 14–16, and 664/665 is a copy pair that **both** stop,
  the fourth and fifth cases of copies agreeing rather than splitting. The four Intermediate Moth
  rows of the batch stop as the encounter mode: 283 (margin 0.487, jet 1.1e1, ±6.5e14), 904/905
  (0.291, jet 1.1e2 and 1.1e3, ±8.3e19 and ±3.2e22) and 856 (1.335, jet 4.4e5, ±6.1e31).
* **stage ①, not ④**: row 153 (defect 3.91e-3, K/r 9.85e6 … 9.85e9 at every box radius tried).

Across all 137 certificates no single pre-build quantity reproduces the stage-④ outcome. Two quantities
were tried and both fail on batch 11: the spectrum margin (426 passes at 0.0246, the batch minimum, while
323 and 324 split at an identical 0.563) and the median degree-3 relative half-width (323 at 1.57e-6 sits
between certified 508 at 1.01e-6 and 349 at 9.3e-7). The ratio (spectrum margin)/(median degree-3
half-width), which batches 6–10 supported, also fails there: 323 gives 3.6e5, inside the range of the
certified rows. What does separate them is the **relative width of the det D enclosure** — certified
4.4e-9 … 0.311 (batch 13's 728 and 729 passed at 0.271 and 0.311), failed 18.8 · 2.5e7 · zero-centred — measured, again, only after `finish`.
Batch 10's ten rows span 2.0e6 … 3.0e8 on the eight that close and 1.0e4 (359),
54 (151) on the two that do not; the earlier failures sit at 1e4 and below (39: margin 3e-10; 8/13/16:
jet 1e4 … 1e5 with margins 5e-2 … 1.3e-1; 40/41, the tightest passes, at 2.7e-4/3.3e-5 = 8). The rule is
empirical, measured after stage ① — and the denominator is only known after the build, which is why it
cannot yet be used to pick candidates. Row 313, which stopped at stage ① in batch 6, was replanned at
1e-29 and certified in batch 7; rows 32 and 17 stopped at ④ in batch 7. No row of batch 8 failed any
stage. Row 927 left this list in batch 5: it had failed **stage ①**, not ④ — the chain link at step
27,341 deviated 1.051×10⁻³⁰ against the plan's 10⁻³⁰ chain width — and a plan at 1e-29 closed all four
stages without changing a single step position. Certificates keep the per-stage verdicts, so these are
"twist not closed", not "orbit unstable".

Independent stage-① status of the certified rows (see the bullets at the top). **Under the v2
verifier of 18–19 December every one of the 110 rows now closes stage ①** (0 refused, 0 unrun;
status bullet above and §6.18 of the report). The table below is kept as the record of the
earlier verifier's refusals (its tube-inflated variational Jacobian and tangent degree 27):

| status | rows |
|---|---|
| closed by the separate verifier at 235 bit | 1, 6, 11, 7 |
| closed only at the raised setting (400 bit, tube 1e−27) | 10, 36, 37, 40, 41, 72, 105 |
| refused at both settings (engine-certified only) | 2, 34, 35 |
| raised setting not yet run (refused at 235 bit) | 107, 162, 163, 191, 192, 212, 240, 261, 308, 309, 546 |
| refused at 235 bit in batch 6 | 4 (K/box 2.76e8), 196 (K/box 2.86e7, chain tolerance 1e-28) |
| refused at 235 bit in batch 7 | 313 (6.20e8), 353 (2.26e9) — chains closed at 1e-25 |
| refused at 235 bit in batch 8 | 511 (2.19e9), 71 (1.72e2), 300 (1.46e9), 405 (3.26e10), 406 (1.83e9), 352 (1.72e9), 350 (5.34e8), 402 (3.68e9), 401 (2.29e11) — 351's chain still refused at 1e-26 |
| refused at 235 bit in batch 9 | 67 (5.36e2), 68 (7.51e2), 194 (1.05e5), 126 (1.89e5), 125 (4.94e6), 193 (9.33e6), 199 (2.71e7), 200 (1.70e6), 124 (7.31e7), 123 (1.53e8) |
| refused at 235 bit in batch 10 | 312 (2.17e8), 358 (2.79e10), 414 (9.71e8) — all at a seeded chain tolerance of 1e-27 |
| refused at 235 bit in batch 11 | 324 (2.73e10 at 1e-23), 349 (6.74e8 at 1e-23); 348, 426, 510, 508, 507 were left not run there |
| refused at 235 bit in batch 12 | 348 (5.39e8 at 1e-23), 426 (1.81e8 at 1e-26), 510 (2.50e8 at 1e-23), 508 (6.91e7 at 1e-26), 507 (chain still refused at 1e-26) — all five break 1e-29 at steps 8,415–16,425 |
| refused at 235 bit, batch-12 certified rows | 642 (1.0318e-29 at 8,643), 643 (1.0402e-29 at 12,535), 444 (1.0630e-29 at 8,822), 590 (1.0438e-29 at 16,519), 591 (1.0290e-29 at 10,143) — ladder not needed, recorded at 1e-29 |
| **not run** in batch 10 (generation over the session budget) | 403, 404, 411, 412, 413 — checkpoints kept, recorded as not run |
| refused at 235 bit in batch 17 | 954 (chain break at step 16,426, deviation 1.0208e-29) — Krawczyk ratio 4.5e-08 in the producer certificate |

Stage ③ requires the order-≤4 divisor gaps `|k₁α₁ + k₂α₂ − m|` to be nonzero. Rows 1 (0.0084),
34/35 (0.0046), 36/37 (0.0042), 40/41 (0.0026), 212 (0.0054), 546 (0.0089) and the batch-5 pair
926/927 (0.0047) have a minimum angle gap below 0.01; they are listed so that a reader applying
a 0.01 margin can see which rows it removes.

`batches` also restricts the work: `batch_results/work/rowNNN/` holds resumable plan, jet
and certificate JSON plus logs; the ~110 MB step cache of an orbit is deleted once its
certificate is `CERTIFIED` (`--keep-cache` keeps it, and any stage can be rebuilt). The
screening and the batch pipeline need numpy/scipy only for the float stage.

## Whole-catalogue screening

`batch/screen_all.py` screens all 971 rows in float64. Stage 1 records ρ (interval-integration
survival), r_min, crossing count, closure error and step count. For the 389 rows with
ρ ≥ 0.01 it builds the 6-dimensional monodromy with dual numbers (the same `kam/series.py`
recursion doubles as the variational equation) and reads s₁, s₂, the 1:-1 Krein gap, the
order-4 non-resonance gap and the quadratic divisor minimum.

```bash
python3 batch/screen_all.py --workers 4 --order 2 --N 14 --eps 1e-10 --hmax 0.3 \
        --samples 6 --no-dual                                  # stage 1, all 971 rows
python3 batch/screen_all.py --rows "$(cat batch_results/rows_rho_ge_0.01.txt)" \
        --workers 4 --N 14 --eps 1e-10 --hmax 0.3 --skip-done \
        --out batch_results/screen_all_twist.jsonl             # stage 2, twist indicators
python3 batch/merge_screening.py && python3 batch/summarize.py
```

It reproduces s₁, s₂, α and ρ of all existing certificates to 1e−8…1e−13 and predicts every
batch-2 verdict, including the failures (margin ≥ 2×10⁻⁴ passes, 1.6×10⁻⁶…1.6×10⁻⁴ fails).
Its limit is stated in the report: it ranks risk, it does not decide, and the stage-④ gate is
the product of the s₂ margin and the cubic jet radius, which the float screen does not measure.

## What this is not

* **Not peer reviewed.** No external referee has checked it; no acceptance is implied.
* **Not a priority claim.** Nguyen's row-88 figure-eight-satellite computation is prior work,
  and his Moth II proof covers row 4, which batch 6 reproduces rather than establishes.
  Rows 1, 4 and 88 already carry KAM proofs in the literature. What is new here is other
  catalogue rows computed with an Arb-based, reproducible pipeline.
* **Not Lyapunov stability.** The invariant 2-tori do not separate the 4-dimensional section.
  Nothing is claimed about asymptotic stability, about trajectories far from the orbit, or
  about robustness under changes of mass or angular momentum.
* **One jet, two normal forms** (row 6 package). Both stage-④ computations consume the same
  enclosed cubic return jet; the verifier checks the normal-form algebra, not the provenance
  of that jet. The weakest link named in v1.0.0 is the row 6 cubic jet with maximum
  coefficient radius `4.43×10⁻⁷`.
* **Independent stage ① closes all 110 orbits under the redesigned v2 verifier (18–19 December), and
  stage ④ survives independently for 106 of the 110.** `batch/independent_batch.py` (separate
  235-bit fixed-point arithmetic, own Taylor models, Gronwall and Krawczyk) now fixes neither
  tolerance: the delivered 1e-35 Krawczyk box and 1e-29 chain tolerance are unchanged and every
  row passes with them (0 refused, 0 unrun, 2,001,316 steps). The redesign is arithmetic only
  (tube-free polynomial variational Jacobian to degree D=45, re-centred frame chain, merged
  dual evaluation); its earlier version refused 106 rows because its own enclosure of `K` was
  wider than the box, a limit of that arithmetic rather than of the orbits. The two Krawczyk
  enclosures are different implementations of the same test, so the agreement is an independent
  re-derivation, not a shared computation.
* **Row 2 is not claimed.** It is used as a cross-check only. Row 6's closest approach is
  `0.3605`; the often-quoted `0.079` belongs to Moth I.

## Reproduce

Python 3.12 and `python-flint 0.9.0` (FLINT 3.6.0). No compiler, CAPD, MPFR headers needed;
numpy/scipy are needed only for the float screening.

```bash
python -m pip install --only-binary=:all: -r requirements.txt
sha256sum -c SHA256SUMS          # the v1.0.0 package files (engine + certificates)

# v1.0.0 four-stage pipeline, delivered drivers
python replay.py 1 --workers 2
python replay.py 6 --workers 7
python verify_twist.py
python test_verify_twist.py
python independent.py 6 2
python checks.py
python review.py

# batch pipeline (this update)
python3 batch_prove.py 212 --workers 4         # ≈ 11 min on 4 vCPU (5387 steps)
python3 batch_prove.py 41 --workers 4          # reproduces the batch-2 certificate
python3 batch/summarize.py
```

`replay.py` regenerates the disposable step caches (≈104 MiB for row 6) and every
certificate; it prints `Four-stage run and separate existence check accepted.` on success and
exits non-zero otherwise. The local reproduction of the v1.0.0 package reproduced `plan*`,
`jet*`, `events*` and `torsion*` byte for byte in the author's environment (Python 3.12.16);
in other environments the numerical content is identical and only the recorded `python`
version string in `jet*`/`torsion*` may differ.

`batch_prove.py` expects the engine either at `astra_delivery/HHT6/` (the author's working
tree) or at the repository root (this layout), and the catalogue at `data/ics_971_100.txt`.

## Files

| Path | Contents |
|---|---|
| `FINAL_ROW6_PROOF.md` | row-6 certificate: all numbers, both rows, reproduction, limitations |
| `out/BATCH_CERTIFICATION_PROGRESS.md` | batch 1–6 report: pipeline, screening, results, independent check, cost, limitations |
| `AUDIT.md` | referee report: the validated time-tail theorem and proof, audit table, wording |
| `VERIFICATION_LOCAL.md` | record of the v1.0.0 reproduction |
| `TWIST_README.md` | derivation and conventions of the independent twist verifier |
| `kam/tm_cauchy.py` | validated time tail (polynomial-defect induction, no extrapolation) |
| `kam/normalform_arb.py` | enclosed Birkhoff normal form and cubic sensitivities |
| `kam/local.py`, `kam/ring.py`, `kam/algebra.py`, `kam/series.py` | propagation core |
| `plan.py build.py verify.py check_events.py catalogue.py finish.py` | the v1.0.0 four-stage pipeline |
| `batch_prove.py` | batch runner: row → four stages → certificate |
| `batch/` | `plan.py build.py verify.py check_events.py finish.py` (row-independent ports), `screen_all.py`, `merge_screening.py`, `summarize.py`, `screen.py` (legacy 55-row survey), `independent_batch.py` (independent ①, v2-2026-12-18: tube-free variational polynomial D=45, re-centred frame chain, dual-evaluation merge) and `verify_independent_all.py` (independent ①/④ driver) |
| `batch_results/HHT_rowNNN.json` | per-orbit certificates (40: 29 certified, 10 twist-not-closed, 1 stage-1 chain-width refusal) |
| `batch_results/BATCH_SUMMARY.json` | machine-readable summary of batches 1–6 + independent-check counts |
| `batch_results/INDEPENDENT_CHECK.json` | independent ①/④ result for all 110 certified orbits: stage ① 110/110 pass (v2-2026-12-18 verifier), stage ④ 106/110, tolerances recorded |
| `batch_results/STAGE4_INDEX.json` | per orbit: spectrum margin, degree-3 jet relative half-width, `det D` width — the two measured conditions behind the stage-④ outcome |
| `batch_results/RETRY_row003.json` | batch-6 retry of row 3: width-invariance measurement, box-radius limits, why stage ④ still does not close |
| `batch_results/independent/` | output evidence of the independent verifiers |
| `batch_results/screening.json` | 971-row float table, twist indicators, 110-row candidate pool |
| `batch_results/screen_all*.jsonl`, `rows_rho_ge_0.01.txt` | raw screening output and the stage-2 row list |
| `batch_results/work/rowNNN/` | resumable plan/jet/certificate JSON for each batch orbit (no step caches) |
| `data/` | catalogue `ics_971_100.txt` (100-digit ICs) and its sources |
| `CLAUDE_DUET_INSTRUCTIONS.md`, `MUSE_INSTRUCTION.md` | hand-over notes for running the batch pipeline elsewhere |
| `independent.py` | separate existence and period verifier |
| `verify_twist.py`, `test_verify_twist.py` | independent stage-④ verifier and tests |
| `rows.json`, `run*.json`, `plan*.json`, `jet*.json`, `events*.json`, `torsion*.json`, `independent*.json`, `twist_independent*.json` | v1.0.0 inputs and certificates with rational endpoints |
| `SHA256SUMS` | manifest of the v1.0.0 package (verify before running it) |
| `expansion_4body_5body/` | public verification package: planar unequal-mass 4-body orbits 53–55 (+ backup `m402`) and 5-body `idx0` plus the five-body 7-orbit independent 20D/16D verification summary (`five_body_all7_indep/`: independent PASS for all 7 — idx6, C4, idx0, idx1, idx2, idx3, idx5; `verify_all7_indep.py` 7/7 orbits; 25–26 December 2026; certificates/stage JSON, results notes, JSON audit scripts; no engine source); Zenodo v2.0.0: [10.5281/zenodo.25643822](https://doi.org/10.5281/zenodo.25643822) |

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

See `CITATION.cff`. BibTeX for the v1.0.2 package:

```bibtex
@software{lee_hht6_kam_2026,
  author  = {Lee, Dongkeun},
  title   = {Computer-assisted KAM certificate for HHT three-body orbit no. 6
             (with figure-eight regression)},
  year    = {2026},
  version = {1.0.2},
  license = {MIT},
  note    = {Arb/FLINT interval-arithmetic certificate; not peer reviewed}
}
```

BibTeX for the v2.0.0 package (Zenodo record 25643822):

```bibtex
@misc{lee_planar_4body_5body_kam_2026,
  author  = {Lee, Dongkeun},
  title   = {Planar unequal-mass four-body and five-body KAM certificates:
             five-body 7-orbit independent 20D/16D verification},
  year    = {2026},
  version = {2.0.0},
  doi     = {10.5281/zenodo.25643822},
  url     = {https://doi.org/10.5281/zenodo.25643822},
  license = {CC-BY-4.0},
  note    = {Interval-arithmetic four-stage certificates; not peer reviewed}
}
```

The batch certificates are published in this repository only (no Zenodo version was minted
for them at the time of writing).
