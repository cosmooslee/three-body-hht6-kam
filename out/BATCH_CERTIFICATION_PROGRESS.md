# 3체 주기 궤도 KAM 안정성 — 1~19차 배치 인증(110궤도)과 전체 독립 검증

**저자: Dongkeun Lee** · 2026-12-16 · 엔진: `fast_engine/kam` C 코어(같은 FLINT 3.6.0 arb/acb, 200 bit, 시간차수 30)
으로 구동한 무수정 `batch/` 4단계 — 배포 엔진 `astra_delivery/HHT6`은 무수정(`SHA256SUMS` 70/70)
· 카탈로그: Hristov·Hristova·Tanikawa (2026) 971개 선형안정 궤도

> English abstract. The batch pipeline (existence by Krawczyk, linear stability, order-4
> non-resonance, third-order twist determinant) now covers five batches over the 971-row
> catalogue: 8 rows in batch 1, 9 in batch 2, 9 in batch 3 (212, 309, 308, 160, 161, 546,
> 240, 162, 163), 5 in batch 4 (927, 261, 191, 107, 192) and 4 in batch 5 (927, 262, 926,
> 195). Batch 3 closed seven of its nine; rows 160 and 161 close stages ①–③ but not the twist
> determinant. Batch 4 closed four of five (261, 191, 192, 107) and stopped row 927 at stage ①:
> at link 27,341 of its chain the local deviation 1.051e-30 exceeded the plan's chain width
> 1e-30. Batch 5 (15 December) closed **all four** rows it ran. Row 927 was replanned at a
> chain width of 1e-29, and the replanned chain is the same chain: 0 of its 27,597 step
> positions differ from the 1e-30 plan, so only the link tolerance changed, not the
> arithmetic. The project now holds four-stage certificates for 28 catalogue rows (27 batch
> rows plus row 6 of the earlier release); one of the 28, the figure-eight row 1, already has
> published proofs, so 27 are beyond the literature and 26 of those have no published or
> conditional KAM result. An independent double check then ran over every certified orbit with
> two verifiers that import no producer code: stage ④ (the cubic twist, through the delivered
> `verify_twist.py`, unmodified) closes 27 of 28 orbits and leaves one determinant undetermined
> (row 10, whose |det D| interval straddles zero); re-running the same verifier with its
> precision constant at 512 bit returns the same interval to 2e-4, so that gap comes from the
> conditioning of the delivered jet boxes, not from the arithmetic, while its second readout
> (the averaged-quartic Hessian) fixes det D negative and overlapping the certificate. Stage ①
> (a separate 235-bit fixed-point existence verifier) closes 3 of 28 and refuses the other 25,
> recording for each the ratio of its own Krawczyk enclosure to the delivered 1e-35 box
> (1.08 … 9.0·10¹¹) and the chain tolerance it used. The two batch-5 long rows (926, 927) close
> that chain only at 1e-22 — the loosest tolerance the verifier still accepts before its own
> Gronwall test breaks — and then refuse the Krawczyk test; that is recorded as a refusal, not
> as a pass. The ratio is a limit of this verifier's accumulated chain width, not of the
> certificates, whose own Krawczyk ratios at the same box radius are 1e-13 … 1e-5. No priority
> claim is made. The delivered engine is unmodified and its SHA256SUMS still verifies.
>
> Batch 6 (15 December) turned to the rows that the 2018 linear-stability paper of
> Dimitrasinovic et al. maps onto the catalogue. Row 4 (Moth II, 2018 label IVa.4.A) closes
> all four stages, and its `det D` interval [−87960.3, −84513.2] **lies inside the published
> enclosure [−89587, −82887] of Nguyen's Moth II KAM proof**, whose high-precision value
> −86236.716 our separate twist verifier reproduces as −86236.718. Rows 8 (VIIb.7.A),
> 13 (VIIb.9.A) and 16 (II.11.A bumblebee) close ①–③ and fail ④, as does row 3 after a
> retry: its plan is bit-identical at chain widths 1e-30 and 1e-33 (3 386 of 3 386 step
> entries equal), and its Krawczyk box cannot be tightened below 1e-37 (1e-42 is refused by
> the Krawczyk test itself). The cause is measured rather than guessed: for these encounter
> orbits the degree-three jet of the return map is enclosed with a median relative
> half-width of 1e+4 … 1e+5 (row 3: 1e+2), against 1e-9 … 1e-5 for every row whose ④ closes,
> so the twist determinant cannot be signed. Row 196 — the Newton-scaled copy of row 195 —
> closes all four stages. The project now holds four-stage certificates for **30 catalogue
> rows** (29 batch rows plus row 6), 27 of them beyond the literature, and two of the 30
> (rows 1 and 4) reproduce published KAM proofs.
>
> Batch 7 (15 December) closed **rows 313 and 353**, and it turned the batch-6 chain-width
> failures into a measured procedure. Rows 313, 32 and 17 all refused stage ① at a chain width
> of 1e-30 with local deviations of 1.01e-30 … 1.06e-30; each was replanned at 1e-29 and in every
> case the replanned chain is the same chain — 0 of 16,580 (313), 0 of 10,867 (32) and 0 of 9,244
> (17) step entries differ, so only the link tolerance changed. Row 313 then closes ①–④
> (312 crossings, 16,580 steps, det D = [−140,452,259.07, −140,448,115.69]) and row 353 (the
> batch-7 pool candidate with the widest spectrum margin, 0.235) closes ①–④ at 330 crossings and
> 17,622 steps, det D = [−806,286,443.47, −805,966,959.56]. Rows 32 (2018 II.17.B, Broucke) and
> 17 (2018 VIIa.11.A) close ①–③ and fail ④ exactly as the encounter-orbit rule predicts: their
> third-order jets are enclosed with relative half-widths of 2.2e+8 and 5.5e+7 and det D is
> symmetric at ±2.0e+32 and ±7.8e+33. Their stage-2 angles agree with the 2018 printed values
> (row 32: 1.4e-7 and 5.3e-6 relative; row 17: 1.3e-5 and 9.3e-4), which takes the 2018 mapping to
> **10 of 11 rows**. A cache that had been built against a superseded plan is rejected by the
> verifier's plan-hash provenance test, so row 32 was rebuilt from scratch after its replan;
> that is recorded here rather than hidden. The project now holds four-stage certificates for
>
> Batch 8 (16 December) moved the pipeline to `fast_engine` (the same FLINT arithmetic through a C core; the
> delivered engine stays untouched and `SHA256SUMS` still verifies 70 of 70) and closed **all ten** rows it ran
> (511, 71, 300, 405, 406, 352, 350, 351, 402, 401; 175,865 steps, 3,222 crossings), two pairs with a positive
> twist determinant. Batch 9 (16 December) first measured that the rho-ranked candidate list cannot close
> stage 4: rows 154, 155, 335 and 334 pass stages 1-3 and fail the twist with `det D` straddling zero — not
> because their jets are bad (154's median degree-3 relative half-width is 3.8e-10, as good as any certified
> row) but because their second pair sits 2e-10 to 4e-10 from the parabolic boundary, where the twist divisor
> vanishes. Row 153 closes its chain after a 1e-28 replan (bit-identical: 0 of 11,556 step entries differ) and
> then refuses the Krawczyk test with defect 3.91e-3 and ratios 9.85e+05 … 9.85e+09 at every box radius.
> Re-ranking the remaining 59 candidates by spectrum margin (s2 - 2 >= 1e-3) instead closed **ten more rows**
> (68, 67, 125, 126, 124, 123, 200, 199, 194, 193; 112,963 steps, 2,088 crossings, five new orbits). The
> independent double check now covers 52 orbits: stage 4 (delivered `verify_twist.py`) closes 51 and leaves row
> 10 undetermined; stage 1 (a separate 235-bit fixed-point verifier) closes 3 and refuses 49, including all ten
> new rows (ratios 5.4e+02 … 1.5e+08), which is a limit of that verifier's accumulated chain width, not of the
> certificates (their own Krawczyk ratios are 1.6e-08 … 4.3e-06). Six further rows of the rho-ranked list (691,
> 690, 841, 842, 910, 911) were **not run**: the float screen puts their second pair already hyperbolic, so stage
> 2 cannot close; they are recorded as not judged, not as failures. The project now holds four-stage
> certificates for **52 catalogue rows** (51 batch rows plus row 6), 49 of them beyond the literature — 29
> distinct orbits after merging the scaled-copy pairs.
>
> Batch 10 (16 December) ran the first ten rows of the list that batch 9 recommended (re-ranked by
> spectrum margin, cheapest first) at a chain width of 1e-29 on `fast_engine`, four lanes, one worker
> each: rows **312, 358, 403, 404, 411, 412, 413 and 414** close all four stages (147,244 of the batch's
> 177,505 contour steps, 2,730 of its 3,282 crossings), and rows **151 and 359** close ①②③ and fail ④. Two of the ten failures are
> measured rather than guessed, and they are the first rows of this project where stage ④ fails although
> the same orbit's partner row passes it: 359 is the scaled copy of 358 (identical s₁, s₂ and order-4
> gaps) but its degree-3 jet is enclosed with a median relative half-width of **3.5e-7** against 7.8e-11
> for 358, so its `det D` comes out as [−7.38e9, +6.48e9] while 358's is [−5.57e8, −5.55e8]; row 151 has
> the widest spectrum margin of the two failures (8.7e-3) yet its median degree-3 half-width is 1.6e-4,
> and its `det D` is ±5.80e15 with `uniform_cubic_radius 0`. Across the ten rows the measured ordering of
> stage ④ is reproduced by the ratio (spectrum margin)/(median degree-3 half-width): 2.0e6 (414, closes),
> 4.7e7 (358, closes), 2.3e5 (411, closes), 3.2e7 (404, closes) … against 1.0e4 (359, fails) and 54 (151,
> fails), so the measured boundary lies between 1e4 and 2e5. The project
> now holds four-stage certificates for **60 catalogue rows** (59 batch rows plus row 6), **57 of them
> beyond the literature — 33 distinct orbits** after merging the 24 scaled-copy pairs. The independent
> double check covers 60 orbits: stage ④ (delivered `verify_twist.py`) closes **58 and leaves rows 10 and
> 412 undetermined** — 412 fails two containment checks because the verifier's own s and α balls, of
> width 1.5e-18, narrowly miss the delivered values although both centres agree to 1e-16, and its partner
> 411 passes 32/32 with the same delivered data. Stage ① (the separate 235-bit verifier) closes 3 of 60 and
> refuses 50; of the eight new rows three were driven to a recorded refusal (312: 2.17e+8, 358: 2.79e+10,
> 414: 9.71e+8 at a chain tolerance of 1e-27) and the other five did not finish inside the session budget
> (17 000–19 500 steps at 235 bit take about 180 s per row to generate; their checkpoints are kept and they
> are recorded as not run, not as passes).
>
> **Batch 11 (16 December 2026, 15:26–19:49 KST)** ran the twelve cheapest rows whose spectrum margin is at
> least 1e-2 — the list batch 10 recommended — at a chain width of 1e-29 on `fast_engine`, four single-worker
> lanes, **201,234 chain steps in 4 h 23 min**. Eight rows close all four stages: **7, 349, 348, 324, 426,
> 510, 508, 507** (139,717 steps, 2,544 crossings); four close stages ①–③ and stop at the twist: **54, 91,
> 323, 321** (61,517 steps). The four failures are not a stability statement about the orbits: in every one of
> them the enclosed det D interval contains zero (54 [−5.42e29, +5.42e29] and 91 [−7.95e25, +7.95e25] are
> exactly symmetric, 323 [−4.34e9, +3.50e9], 321 [−1.04e15, +1.04e15]). The quantity that separates the two
> groups is the **relative width of that enclosure**: 4.4e-9 … 0.103 for the eight certified rows against
> 18.8 (323), 2.5e7 (321) and a zero-centred interval with no ratio at all (54, 91). The spectrum margin that
> ranked the queue does not predict stage ④ — 426 passes with the smallest margin of the batch (0.0246) and
> 323 splits from its scaled copy 324 at an identical margin of 0.563 — and neither does the degree-3 jet
> column alone (323 sits at 1.57e-6, between certified 508 at 1.01e-6 and 349 at 9.3e-7). Rows 7 and 510 are
> scaled copies of the already certified 6 and 511, so batch 11 adds **five distinct orbits** (348/349, 324,
> 426, 507, 508); the 65 rows outside {1, 4, 88} reduce to **38 distinct orbits**, and the project now holds
> four-stage certificates for **68 catalogue rows** (67 batch rows plus row 6). The independent double check
> now covers 68 orbits: stage ④ closes **66** (the new eight all pass 32/32) and leaves rows 10 and 412
> undetermined; stage ① closes **4** — the new row 7 passes it (crossings 42, 2,247 steps), and rows 324 and
> 349 were driven to recorded refusals (their 235-bit chain closes only at a tolerance of 1e-23, one decade
> above the measured accumulation of 1.0e-26 at step 16,448 and 1.0e-24 at 16,889, and at that width the
> verifier's own Krawczyk enclosure is 2.7e+10 and 6.7e+8 times the fixed 1e-35 box), while rows 348, 426,
> 510, 508 and 507 did not finish generating inside the session budget and are recorded as not run.
> No priority claim is made. The delivered engine is unmodified and
> its SHA256SUMS still verifies 70 of 70.
>
> Batch 18 (18 December) ran the eight rows the batch-17 report listed first — 836 and 935 (the widest
> remaining spectrum margins), the copy pair 702/701, and the copy pairs 645/644 and 483/482 — at a chain
> width of 1e-29 on `fast_engine`, four rows planned in parallel and one build lane of four workers.
> **Seven of the eight close all four stages** (935, 836, 701, 644, 645, 482, 483; 168,890 of the batch's
> 193,271 chain steps and 3,054 of its 3,504 crossings) and only 702 stops, at the twist. 702 is the
> Newton-scaled copy of certified 701: the two rows agree in s1, s2 and the order-4 gaps to ten digits,
> but 702's degree-three jet is enclosed with a median relative half-width of 9.9e-7 against 4.5e-8 for
> 701, so its det D interval comes out as ±4.32e12 while 701's is [−6.7885e12, −6.7368e12]. That is the
> fifth copy pair to split at stage 4 (323/324, 443/444, 958/959, 686/687 by enclosure width) and the
> clearest one yet, because the pair differs only in the sealing width of the delivered jet. The other two
> pairs agree in their verdict — 644/645 and 482/483 both certify, with det D relative widths 8.6e-3 vs
> 2.9e-4 and 2.9e-4 vs 3.9e-3 — so the copy rule reads the same way from both sides. The threshold-free
> pre-record matched 8 of 8 (cumulative 35 of 35). The project now holds four-stage certificates for
> **106 catalogue rows** (105 batch rows plus row 6), **103 of them beyond the literature — 63 distinct
> orbits** after merging the scaled-copy pairs. The independent double check covers 106 orbits: stage ④
> (the delivered `verify_twist.py`, unmodified) closes **102** and leaves four undetermined — rows 10, 412
> and 685 as before, plus row 644, whose verifier balls miss the delivered s and alpha enclosures by
> 4.0e-20 and 8.6e-21 at the boundary while its copy row 645 passes the same two checks because its own
> balls are wider (4.4e-16 against 1.4e-17). Stage ① (the separate 235-bit fixed-point verifier) closes
> 4 of 106 and refuses the other 102, including all seven new rows, which break their 1e-29 chain at steps
> 8,369 to 16,414 with deviations 1.0069e-29 to 1.0420e-29 — a limit of that verifier's accumulated
> lattice error, not of the certificates (their own Krawczyk ratios are 3.3e-8 to 1.4e-6 at the 1e-35
> box). No priority claim is made. The delivered engine is unmodified and its SHA256SUMS still verifies
> 70 of 70.
>
> Batch 19 (18 December) ran the last six viable rows of the 110-row pool — 929, 940, the copy pair
> 705/706 and the copy pair 249/250 — at a chain width of 1e-29 on `fast_engine`, planned in parallel
> (4 + 2 rows, 8 min for 134,654 steps) and built in one lane of four workers (2 h 14 min).
> **Four of the six close all four stages**: 929 (27,578 steps, 510 crossings, det D
> [-7.7052e8, -7.6397e8], relative width 8.54e-3), 940 (27,515 steps, 510 crossings,
> [-8.4021e7, -8.2933e7], 1.30e-2), 705 (25,124 steps, 450 crossings, [-1.3837e9, -1.3796e9],
> 2.96e-3) and 706 (24,218 steps, 450 crossings, [-9.1893e8, -9.0971e8], 1.01e-2). Rows 249 and 250
> are the scaled-copy pair of one Figure8 orbit: identical s1 (-1.9942807366), s2 (1.9946498043) and
> order-4 angle gap (7.90e-4, next to a 2:2 near-resonance); both close stages 1-3 and both stop at
> stage 4 with det D straddling zero — [-1.9825e14, +1.9386e14] for 249 and [-7.2619e15, +7.2588e15]
> for 250 — while their degree-3 jet widths differ 7.3× (6.5e-7 vs 4.8e-6). With this batch the
> 110-row viable pool is fully judged: 90 certified and 20 stopped at stage 4. The threshold-free
> pre-record matched 6 of 6 (cumulative 41 of 41). The project now holds four-stage certificates for
> **110 catalogue rows** (109 batch rows plus row 6), **107 of them beyond the literature — 66
> distinct orbits** after merging the scaled-copy pairs. The independent double check covers 110
> orbits: stage ④ closes **106** and leaves four undetermined (rows 10, 412, 685, 644); stage ①
> closes 4 and refuses 106, including all four new rows, which break their 1e-29 chain at steps
> 8,836 to 11,689 with deviations 1.0055e-29 to 1.0260e-29. No priority claim is made. The delivered
> engine is unmodified and its SHA256SUMS still verifies 70 of 70.
>
> **Independent stage-① re-check (19 December).** The separate 235-bit verifier
> `batch/independent_batch.py` was redesigned (v2-2026-12-18: tube-free polynomial
> variational Jacobian to tangent degree D=45, chain kept in a re-centred frame, merged
> dual evaluation) and re-ran all 110 certified orbits with the delivered 1e-35 Krawczyk
> box and 1e-29 chain tolerance unchanged and no test weakened: **stage ① now closes 110
> of 110** (0 refused, 0 unrun, 2,001,316 steps; largest contraction 3.344e-24 row 358,
> largest peak deviation 1.9076e-30 row 698, largest K_distance 5.72e-44 row 4). The
> earlier 106 refusals were a limit of the previous arithmetic (tube-inflated variational
> Jacobian, degree-27 tangent series), not of the orbits. Stage ④ remains 106 of 110
> (rows 10, 412, 685, 644 undetermined). No priority claim is made.

---

## 0. 한 줄 요약

**19차 배치(2026-12-18 13:50 ~ 16:14, `fast_engine`·전 행 사슬 폭 1e−29)는 후보 풀의 마지막 6행
134,654스텝을 모두 판정해 4행을 4/4로 인증**했습니다 — **929·940·705·706**(104,435스텝·교차 1,920회).
④에서 멈춘 행은 **249·250**의 사본 쌍입니다(det D [−1.98e14, +1.94e14]·[−7.26e15, +7.26e15], 둘 다 0 포함).
누적은 **인증서 151개 중 인증 109개, 문헌 밖 인증 107행·고유 66궤도**이고, **110행 viable 후보 풀이
판정 완료로 닫혔습니다**(풀 인증 90 · ④ 정지 20).

**이 배치의 두 사본 쌍은 서로 반대 방향의 대조군입니다.** 705/706은 jet 봉인 폭이 3.2배(1.56e−7 대 4.93e−7),
det D 상대 폭이 3.4배(2.96e−3 대 1.01e−2) 차이인데 **둘 다 인증**됐고, 249/250은 jet 폭 7.3배
(6.5e−7 대 4.8e−6), det D 외피 폭 37배(3.92e14 대 1.45e16)로 **둘 다 0을 안았습니다**. 18차까지의
관측과 같은 방향입니다 — ④의 판정은 스크리닝 여유(이번 인증 2.6e−3~6.9e−3, 정지 5.35e−3)가 아니라
`finish` 뒤에 보이는 jet 봉인 폭과 det D 외피가 가릅니다.

**249/250은 ①~③을 통과하고 ④에서만 멈췄습니다.** 두 행의 스펙트럼은 2:2 근공명(−2,−2)에 가까워
③ 최소 각 간격이 7.90e−4(인증 행 중 403/404의 2.25e−4 다음으로 작음)인데 ③은 그 간격으로 통과하고,
④에서 det D가 0을 안습니다. 궤도의 불안정 진술이 아니라 twist 부호를 확정하지 못한 기록입니다.

**④ 사전 기록은 문턱 없이 6/6 적중했습니다**(누적 41/41). `finish` 직후 det D 상대 폭을 적어 4행을
통과(2.96e−03~1.30e−02), 0을 걸친 249·250을 정지로 불렀습니다.

**독립 검증.** ④는 신규 인증 4행 전부 32/32 PASS. ①은 4행 전부 1e−29 사슬 거절(step 8,836~11,689).
누적 ④는 **106/110 통과, 미확정 4**(row 10·412·685·644)입니다.

**독립 ① 재검증 완료(2026-12-19).** 재설계한 v2 검증기(관 미포함 변분 다항식 D=45·재중심 프레임 사슬·
쌍대 평가 병합)로 인증 110행 전부를 전달된 1e−35 상자·1e−29 사슬 허용치 그대로 다시 돌려 **110/110
통과(거절 0·미실행 0, 총 2,001,316스텝)**했습니다. 최대 contraction 3.344e−24(row 358), 최대 peak
deviation 1.9076e−30(row 698), 최대 K_distance 5.72e−44(row 4)입니다. ④는 그대로 **106/110**(미확정
row 10·412·685·644)입니다(§6.18).

**실행기 변경 없음.** `drive19.py`는 `drive18.py`의 사본이고, 산술·단계 정의·산출 형식은 18차와 같습니다.

## 1. 파이프라인

### 1.1 구조

| 단계 | 파일 | 하는 일 |
|---|---|---|
| screen | `batch/screen_all.py` | **신규.** 971행 전체 float 스크리닝. 1차(전 행: ρ·r_min·교차수·닫힘오차·스텝수)와 2차(ρ ≥ 0.01인 행: 6성분 dual 수 → 변분방정식 → 6D 모노드로미 → q₃=0 단면 4D 선형부 → s·α·간극) |
| merge | `batch/merge_screening.py` | **신규.** 두 단계 결과를 `batch_results/screening.json`으로 병합, 문헌/기인증/실패 표시와 후보 풀 판정 |
| summarize | `batch/summarize.py` | **신규.** 궤도별 인증서에서 `BATCH_SUMMARY.json` 재생성 |
| plan | `batch/plan.py` | 카탈로그 (vx,vy,T)에서 고정 스텝 사슬. 스텝마다 `tm_cauchy`의 해석적 시간 꼬리 부등식으로 절단 오차 검증(200 bit, N=30, 스텝 상한 0.075) |
| build | `batch/build.py` | 스텝별 국소 jet 캐시 재계산(멀티프로세스, 재개 지원, 잘린 마지막 줄 폐기) |
| verify | `batch/verify.py` | 사슬 연결·교차 검출·Krawczyk 존재/유일성(DF = DΦ − I)·오일러 가역자 불변·진짜 교차 시각의 3차 jet |
| events | `batch/check_events.py` | syzygy 단어와 더 짧은 라벨 주기가 없음의 검증 |
| finish | `batch/finish.py` | 밀폐 Birkhoff 3차 정규형: 타원 쌍, 4차 이하 비공명, twist det D ≠ 0 |
| cert | `batch_prove.py` | 4단계 판정·구간·해시·비용을 `batch_results/HHT_rowNNN.json`으로 |

### 1.2 원본 무수정

`astra_delivery/HHT6/kam/*.py`(tm_cauchy, normalform_arb, local, ring, series, algebra)는
**한 줄도 고치지 않고** import만 합니다. `batch/screen_all.py`도 같은 원칙입니다 — 새로 만든 것은
level-1 대수 두 개(`FloatL1`, `DualL1`)뿐이고, 시계열 생성 자체는 엔진의 `kam/series.py: Series`를
그대로 씁니다. 작업 종료 시 `sha256sum -c SHA256SUMS` **전 항목 OK**를 재확인했습니다(§7).

### 1.3 재현

```bash
cd three-body-kam
python3 batch_prove.py 2 --workers 4                      # 한 궤도, 네 단계 + 인증서
python3 batch_prove.py 105 --workers 4 --width 1e-30      # 긴 궤도는 호출을 나눠 재개
python3 batch/screen_all.py --workers 4 --order 2 --N 14 --eps 1e-10 --hmax 0.3 \
        --samples 6 --no-dual                             # 1차: 971행 전부
python3 batch/screen_all.py --rows "$(cat batch_results/rows_rho_ge_0.01.txt)" --workers 4 --N 14 \
        --eps 1e-10 --hmax 0.3 --skip-done \
        --out batch_results/screen_all_twist.jsonl        # 2차: twist 지표
python3 batch/merge_screening.py && python3 batch/summarize.py
```

`--radius`는 Krawczyk 상자 반경(기본 `auto`: 1e−35 → 1e−37 → 1e−34 → 1e−33 → 1e−36 → 1e−32 사다리),
`--width`는 사슬 폭입니다. **이번 2차 배치·추가 인증 9행은 모두 r = 1e−35, W = 1e−30에서 첫 시도로 통과**했습니다
(1차의 row 3만 r = 1e−37이 필요했습니다).

---

## 2. 전체 971행 스크리닝

### 2.1 왜 지표를 늘렸나

1차 배치는 후보를 `ρ = r_min·|E|` 하나로 줄 세웠습니다. 그런데 1차에서 **ρ가 두 번째로 큰 row 39가 ④에서
무너졌습니다**. 원인은 근접 조우가 아니라 **두 번째 승수 쌍이 포물선 경계에 붙어 있던 것**
(s₂ = 2 − 3·10⁻¹⁰, α₂ = 2.7·10⁻⁶ → 2차 나눗셈 1.7·10⁻⁵ → det D 구간 ±2.4·10¹⁶). 즉 ρ는 ①의 생존만
말해 주고 ④의 생존은 말해 주지 않습니다. 그래서 스크리닝에 네 가지를 더했습니다.

| 지표 | 정의 | 무엇을 예고하나 |
|---|---|---|
| ρ | r_min·\|E\| | 구간 적분 생존(①)·근접 조우로 인한 3차 jet 반경 폭발(④) |
| **s₂ 여유** | 2 − \|s₂\| (그리고 2 − \|s₁\|) | 타원 쌍이 포물선(λ = ±1)에 붙은 정도 → ②·④ |
| **1:-1 Krein 간극** | \|s₂ − s₁\| | 두 쌍의 주파수가 같아지는 1:-1 공명 접근 → ③·④ |
| **비공명 간극** | min \|k₁α₁ + k₂α₂ − m\|, 1 ≤ \|k₁\|+\|k₂\| ≤ 4 | ③의 실제 게이트 |
| **2차 나눗셈 간극** | min \|k·α − αᵢ\|, \|k\| = 2 | 정규형 2차 나눗셈의 붕괴(작을수록 D 행렬이 커짐) → ④ |

`s₁, s₂`는 인증서와 **같은 식**으로 뽑았습니다: 4×4 선형부 L에 대해
A = tr L, B = (A² − tr L²)/2, disc = A² − 4(B−2), s = (A ∓ √disc)/2, α = arccos(s/2)/2π
(`kam/normalform_arb.py: spectrum()`과 동일).

### 2.2 계산 방법 (원본 무수정)

* 상태는 엔진의 축소 모델 `kam/algebra.py: rhs_l1`을 그대로 씁니다 —
  q = (q₁,q₂,q₃), p = (p₁,p₂,p₃), 초기값 (2, 1, 0, vx, −2vx, 2vy), H = −5/2 + 3(vx²+vy²).
  syzygy 단면은 q₃ = 0, 세 쌍거리는 q₁, √(q₂²+q₃²), √((q₁−q₂)²+q₃²)입니다.
* 시계열은 `kam/series.py: Series`를 새 level-1 대수로 구동합니다. 1차는 `FloatL1`(보통 double),
  2차는 `DualL1`(값 + 초기 6좌표에 대한 기울기 6개)입니다. dual로 빌드하면 **같은 재귀가 곧 변분방정식**이
  되어 모노드로미가 따라 나옵니다(손으로 쓴 36개 야코비 항 없음).
* 6D 모노드로미 M에서 4D 단면 사상의 선형부를 만듭니다: 에너지로 p₃를 정하는 사상 E(6×4)를 곱하고,
  q₃ 변위를 없애는 반환시간 보정(−f·N[2,:]/f[3])을 적용한 뒤 (q₁,q₂,p₁,p₂) 행만 취합니다.

### 2.3 검증 — 8개 인증서와 대조

| row | s₁ (Arb) | s₁ (float) 차이 | s₂ (Arb) | s₂ (float) 차이 | α₂ 대조 |
|---|---|---|---|---|---|
| 1 | −0.5951933350 | 8.7e−14 | 1.9971999642 | 1.3e−13 | 일치 |
| 2 | −1.9973984153 | 1.9e−11 | 1.0821057672 | 5.6e−12 | 일치 |
| 10 | 0.8174695027 | 2.3e−10 | 1.9669881027 | 2.4e−09 | 일치 |
| 36 | 1.8737748318 | 3.1e−08 | 1.9878564821 | 2.6e−08 | 일치 |
| 39 | −0.8715892305 | 1.4e−11 | 1.9999999997 | 2.4e−12 | 일치 |
| 40 | 1.9256215893 | 5.2e−11 | 1.9997275907 | 4.4e−11 | 일치 |
| 9 | −0.4973406541 | 1.3e−10 | −0.3718225670 | 7.2e−10 | 일치 |
| 3 | −1.4469518788 | 2.5e−08 | 1.9998809788 | 2.7e−08 | 일치 |

추가 대조: row 6(기발표 인증서, release_HHT6)의 s = (−0.2775772005, 1.0870625332)은
**짝 row 7의 스크리닝 값 s₂ = 1.0870625332, s₂ 여유 0.913**과 일치합니다.
ρ도 1차 조사값과 1e−6 이내로 같습니다(row 2: 0.109846, row 3: 0.015396, row 10: 0.408000).

### 2.4 결과 분포 (971행 완료, 예외 0건)

| 항목 | 행 수 |
|---|---|
| float 1차 조사 완료 | **971 / 971** |
| ρ ≥ 0.1 (구간 적분이 버틸 만한 행) | 347 |
| ρ ≥ 0.5 | 284 |
| twist 지표 계산(ρ ≥ 0.01) | **389** |
| 그중 s₂ 여유 < 1e−3 (**근포물선**) | **231** |
| 그중 s₂ 여유 ≥ 1e−3 | 144 |
| 그중 s₂ 여유 ≥ 0.1 | 70 |
| **후보 풀**(ρ ≥ 0.1 · s₂ 여유 ≥ 1e−3 · 2차 나눗셈 ≥ 1e−3 · Krein 간극 ≥ 1e−2, 기인증·문헌·짝 제외) | **110** |
| ρ < 0.01이라 twist 미계산 | 596 |

두 가지가 눈에 띕니다.

1. **Figure-8 계열의 대부분은 포물선 경계에 붙어 있습니다.** 389행 중 231행이 s₂ 여유 < 1e−3이고,
   그중 58행은 float에서 여유가 **음수**로 나옵니다(910·911·691·155·334·90 등 — s₁·s₂가 모두 2 근처,
   예: 910 = 1.999765 / 2.000235). 14행은 판별식이 0 이하라(465·840 등) 쌍이 복소가 됩니다.
   이들은 **선형안정 경계 자체에 놓인 행**이고, 부호는 Arb 정밀도로만 가릴 수 있습니다(② 게이트가 판정).
   어떤 경우든 ④ twist는 닫히지 않습니다. 실제로 1차의 39(여유 3e−10), 2차의 38(1.7e−6)이 여기서
   무너졌습니다. 반대로 41(2.7e−4)·40(2.7e−4)·34·35(1.4e−2)·37(1.2e−2)·72(9.0e−2)·105(0.48)는
   여유가 커서 모두 통과했습니다.
2. **ρ가 큰 행이 곧 좋은 후보는 아닙니다.** 후보 110행 중 상위는 ρ 0.37~0.53이면서 s₂ 여유가 0.6~1.8인
   행들입니다(아래 표). 이들은 1차 스크리닝(ρ 정렬)에서는 10위 밖이었습니다.

### 2.5 상위 후보 (s₂ 여유 순)

| row | T | 스텝(계획) | ρ | s₂ 여유 | 2차 나눗셈 | Krein 간극 |
|---|---|---|---|---|---|---|
| 212 | 436.68 | 5387 | 0.438 | 1.81e+00 | 2.08e−01 | 0.340 |
| 309 | 401.03 | 5881 | 0.493 | 1.30e+00 | 2.29e−01 | 0.477 |
| 308 | 267.62 | 5972 | 0.493 | 1.30e+00 | 2.29e−01 | 0.477 |
| 508 | 587.05 | 7380 | 0.530 | 1.06e+00 | 4.90e−02 | 1.694 |
| 545 | 687.66 | 8458 | 0.419 | 1.16e+00 | 7.79e−02 | 1.263 |
| 687 | 694.58 | 9287 | 0.372 | 1.17e+00 | 6.53e−02 | 1.425 |
| 955 | 732.38 | 9522 | 0.518 | 1.04e+00 | 1.26e−01 | 1.241 |
| 546 | 309.99 | 8638 | 0.385 | 9.68e−01 | 2.94e−01 | 0.235 |
| 160 | 339.06 | 4729 | 0.429 | 8.30e−01 | 6.42e−02 | 1.006 |
| 161 | 366.64 | 4723 | 0.429 | 8.30e−01 | 6.42e−02 | 1.006 |
| 348 | 266.13 | 6352 | 0.522 | 6.65e−01 | 3.48e−02 | 2.345 |
| 240 | 225.10 | 5157 | 0.509 | 6.17e−01 | 8.75e−02 | 0.414 |
| 162 | 178.14 | 4756 | 0.416 | 6.08e−01 | 1.22e−02 | 1.607 |
| 163 | 186.33 | 4751 | 0.416 | 6.08e−01 | 1.22e−02 | 1.607 |
| 323 | 248.95 | 6616 | 0.419 | 5.63e−01 | 1.24e−01 | 2.856 |

(전체 110행과 971행 표는 `batch_results/screening.json`. `pool_top`이 상위 40행입니다.)

### 2.6 스크리닝의 한계

* **float64입니다.** s는 약 1e−8, 간극은 1e−8 이하가 잡음 바닥입니다. row 39의 3e−10 같은 값은
  "2 − 1e−8 이내"로만 읽어야 합니다. 최종 판정은 언제나 Arb 인증서입니다.
* **3차 jet 크기는 재지 않습니다.** row 33(여유 1.6e−4)이 실패하고 row 41(여유 2.7e−4)이 통과한 것은
  경계가 s₂ 하나로 정해지지 않는다는 뜻입니다 — ④는 s₂ 여유와 3차 jet 반경의 **곱**으로 갈립니다.
  스크리닝은 "위험 순서"를 주고, 최종 게이트는 실행이 정합니다.
* ρ < 0.01인 596행은 twist 지표를 계산하지 않았습니다. 1차에서 ρ = 0.0154인 row 3이 이미 ④에서
  무너졌으므로 이 구간은 twist와 무관하게 인증 불가입니다.
* 짝(같은 T*)은 같은 스펙트럼을 줍니다. 34/35, 36/37, 40/41, 10/11이 그 예이고, 이는 카탈로그의
  구조이지 계산 오류가 아닙니다.

---

## 3. 2차 배치 결과

### 3.1 요약

| row | 영역 | 판정 | ① | ② | ③ | ④ | 스크리닝 예측(s₂ 여유) |
|---|---|---|---|---|---|---|---|
| **11** | Figure8 #5 | **CERTIFIED** | PASS | PASS | PASS | PASS | 3.3e−02 |
| **41** | Figure8 #14 | **CERTIFIED** | PASS | PASS | PASS | PASS | 2.7e−04 |
| **37** | Figure8 #10 | **CERTIFIED** | PASS | PASS | PASS | PASS | 1.2e−02 |
| **34** | Figure8 #7 | **CERTIFIED** | PASS | PASS | PASS | PASS | 1.4e−02 |
| **35** | Figure8 #8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 1.4e−02 |
| 38 | Figure8 | FAILED | PASS | PASS | PASS | **미완** | **1.6e−06** |
| 33 | Figure8 | FAILED | PASS | PASS | PASS | **미완** | **1.6e−04** |
| **72** | Figure8 (추가) | **CERTIFIED** | PASS | PASS | PASS | PASS | 9.0e−02 |
| **105** | Figure8 (추가) | **CERTIFIED** | PASS | PASS | PASS | PASS | 4.8e−01 |

추가 2행(72, 105)은 전체 971행 스크리닝의 후보 풀에서 "여유가 가장 큰데 비용이 낮은" 순으로 골랐습니다.

### 3.2 ① 존재성 (Krawczyk, 단일 사격)

| row | 상자 반경 r | 사슬 폭 W | 결함 ‖K−z‖ 상한 | K/r | 교차 수 | 스텝 | 발행 T 포함 |
|---|---|---|---|---|---|---|---|
| 11 | 1e−35 | 1e−30 | 1.1e−20 | 6.9e−08 | 48 | 2737 | O |
| 41 | 1e−35 | 1e−30 | 4.4e−19 | 1.9e−07 | 102 | 5477 | O |
| 37 | 1e−35 | 1e−30 | 2.8e−20 | 6.1e−08 | 102 | 5479 | O |
| 34 | 1e−35 | 1e−30 | 1.0e−19 | 3.9e−07 | 102 | 5528 | O |
| 35 | 1e−35 | 1e−30 | 4.9e−20 | 1.2e−07 | 102 | 5527 | O |
| 72 | 1e−35 | 1e−30 | 1.5e−20 | 1.6e−08 | 144 | 7628 | O |
| 105 | 1e−35 | 1e−30 | 1.3e−20 | 5.4e−09 | 186 | 10453 | O |
| 38 | 1e−35 | 1e−30 | 1.2e−14 | 1.8e−02 | 102 | 5460 | O |
| 33 | 1e−35 | 1e−30 | 1.3e−15 | 1.4e−03 | 102 | 5535 | O |

9행 모두 K/r < 1이고, 계산된 주기 구간이 카탈로그의 발행 T를 포함합니다(존재·유일성까지 닫힘).
실패한 38·33도 ①은 여유 있게 통과했습니다(K/r은 각각 0.018, 0.0014로 통과 행보다 크지만 1 미만).

### 3.3 ② 선형안정 · ③ 비공명 · ④ twist

| row | s₁ | s₂ | α₂ | 비공명 최소간극 | 2차 나눗셈 최소 | det D | ④ |
|---|---|---|---|---|---|---|---|
| 11 | 0.817469502676 | 1.966988102730 | 2.896e−02 | 2.896e−02 (−1,0) | 0.1817 | [−114981.0166, −114980.9591] | PASS |
| 41 | 1.925621589259 | 1.999727590722 | 2.627e−03 | 2.627e−03 (−1,0) | 0.01651 | [−704287.9, −704285.1] | PASS |
| 37 | 1.873774831803 | 1.987856482098 | 1.755e−02 | 4.204e−03 (3,−1) | 0.1102 | [−1.504355e7, −1.504354e7] | PASS |
| 34 | 1.895868245559 | 1.986155904874 | 1.874e−02 | 4.628e−03 (3,−1) | 0.0886 | [−2.832771e8, −2.832758e8] | PASS |
| 35 | 1.895868245559 | 1.986155904874 | 1.874e−02 | 4.628e−03 (3,−1) | 0.0886 | [−2.817496e8, −2.817490e8] | PASS |
| 72 | 1.489152344718 | 1.910335185876 | 4.784e−02 | 2.065e−02 (2,−1) | 0.1297 | [−3004150.9, −3004150.1] | PASS |
| 105 | −1.521434976349 | −0.186193965750 | 2.648e−01 | 3.999e−02 (−1,−2) | 0.2506 | [−1.496824e7, −1.496820e7] | PASS |
| 38 | 1.509270278854 | 1.999998343382 | 2.048e−04 | 2.048e−04 (−1,0) | 0.001287 | ±1.06e12 (0 포함) | **미완** |
| 33 | −1.674017867455 | 1.999843111125 | 1.994e−03 | 1.994e−03 (−1,0) | 0.01253 | ±2.2e8 (0 포함) | **미완** |

s = λ + 1/λ이고, 두 근이 (−2, 2) 안의 서로 다른 실수이면 두 타원 쌍 = 선형안정입니다.
### 3.4 실패 2건 — 스크리닝이 예고한 그 자리

**(가) row 38.** s₂ = 1.9999983434 (2와의 거리 **1.7e−6**), α₂ = 2.05e−4, 2차 나눗셈 1.29e−3.
정규형 2차 나눗셈이 무너져 D 성분이 커지고, 3차 jet과 곱해져 det D 구간이 **±1.06e12**로 벌어집니다.
구간 폭이 2.1e12입니다. **ρ = 0.576으로 이번 배치에서 가장 좋은 ① 조건**이었는데도
④가 닫히지 않았습니다 — ρ 단독 스크리닝의 한계를 그대로 보여 주는 사례입니다.

**(나) row 33.** s₂ = 1.9998431111 (거리 1.6e−4), α₂ = 1.99e−3, 2차 나눗셈 1.25e−2, det D 구간 ±2.2e8.
38보다 여유가 100배 큰데도 닫히지 않았습니다. 균일 3차 반경이 0.01로 작아(=3차 jet이 큼)
"여유 × 3차 반경"의 곱이 게이트를 넘지 못한 경우입니다. 같은 계열에서 **41(여유 2.7e−4)은 통과**했으므로,
경계는 s₂ 하나가 아니라 s₂ 여유와 3차 jet 크기의 곱으로 정해집니다. 이 곱을 float로 미리 재는 것은
현재 스크리닝에 없습니다(§2.6, §6-2).

두 행 모두 **①②③은 닫혔으므로** 궤도가 없거나 불안정한 것이 아니라 **twist 인증만 남은 상태**이며,
인증서의 `stage_verdicts`에 그대로 남겼습니다.

### 3.5 예측 대조 (스크리닝 → 실제)

| row | 예측 s₂ (float) | Arb s₂ | 차이 | 예측 s₂ 여유 | 실제 판정 |
|---|---|---|---|---|---|
| 11 | 1.9669881003 | 1.9669881027 | 2.4e−09 | 3.30e−02 | PASS |
| 41 | 1.9997275864 | 1.9997275907 | 4.3e−09 | 2.72e−04 | PASS |
| 37 | 1.9878564881 | 1.9878564821 | 6.0e−09 | 1.21e−02 | PASS |
| 34 | 1.9861557980 | 1.9861559049 | 1.1e−07 | 1.38e−02 | PASS |
| 35 | 1.9861560927 | 1.9861559049 | 1.9e−07 | 1.38e−02 | PASS |
| 72 | 1.9103351872 | 1.9103351859 | 1.3e−09 | 8.97e−02 | PASS |
| 105 | −0.1861939679 | −0.1861939657 | 2.2e−09 | 4.79e−01 | PASS |
| 38 | 1.9999983574 | 1.9999983434 | 1.4e−08 | 1.64e−06 | **FAIL** |
| 33 | 1.9998430901 | 1.9998431111 | 2.1e−08 | 1.57e−04 | **FAIL** |

즉 스크리닝은 **판정을 9행 모두 맞혔습니다**(임계값을 "여유 ≥ 2e−4"로 두면 41은 통과, 33·38은 실패).
float만으로 Arb 판정을 재현할 수 있다는 뜻이고, 동시에 임계값이 아슬아슬한 구간(1e−4~3e−4)이
존재한다는 뜻이기도 합니다.

### 3.6 추가 인증 2행

| row | 영역 | T | 스텝 | 교차 | s₁ | s₂ | det D | 근거 |
|---|---|---|---|---|---|---|---|---|
| 72 | Figure8 | 199.68 | 7628 | 144 | 1.489152344718 | 1.910335185876 | [−3004150.9, −3004150.1] | 후보 풀 s₂ 여유 9.0e−2, 스텝 7628 |
| 105 | Figure8 | 149.18 | 10453 | 186 | −1.521434976349 | −0.186193965750 | [−1.496824e7, −1.496820e7] | 후보 풀 s₂ 여유 4.8e−1(최상위), 스텝 10453 |

105는 s₂가 **−0.186**으로 2에서 아주 먼, 이번 인증 중 가장 안전한 스펙트럼입니다. 105의 3차 jet 반경은
1.3e−2로 크지만 여유가 커서 det D가 4e1 폭으로 닫혔습니다(§3.4의 곱 논리와 일치).

---

## 4. 누적 결과 (1~19차 151행 계산 · 인증서 151개 중 인증 109개, 문헌 밖 인증 궤도 107행·고유 66궤도)

### 4.1 인증된 궤도

| row | 영역 | 배치 | s₁ | s₂ | det D | 교차 | 스텝 |
|---|---|---|---|---|---|---|---|
| 1 | Figure-8 (대조군) | 1 | −0.5951933350 | 1.9971999642 | [−15.30307932, −15.30307932] | 6 | 311 |
| 2 | Moth I (조건부 선행값 대조) | 1 | −1.9973984153 | 1.0821057672 | [−1230.1162, −1230.0610] | 16 | 1362 |
| 6 | Figure8 #2 | release | −0.2775772005 | 1.0870625332 | [−8657050.913, −8657050.851] | 42 | 2320 |
| **10** | Figure8 #4 | 1 | 0.8174695027 | 1.9669881027 | [−157691.14, −87296.10] | 48 | 2744 |
| **11** | Figure8 #5 | 2 | 0.8174695027 | 1.9669881027 | [−114981.02, −114980.96] | 48 | 2737 |
| **34** | Figure8 #7 | 2 | 1.8958682456 | 1.9861559049 | [−2.832771e8, −2.832758e8] | 102 | 5528 |
| **35** | Figure8 #8 | 2 | 1.8958682456 | 1.9861559049 | [−2.817496e8, −2.817490e8] | 102 | 5527 |
| **36** | Figure8 #9 | 1 | 1.8737748318 | 1.9878564821 | [−1.505298e7, −1.505298e7] | 102 | 5479 |
| **37** | Figure8 #10 | 2 | 1.8737748318 | 1.9878564821 | [−1.504355e7, −1.504354e7] | 102 | 5479 |
| **40** | Figure8 #13 | 1 | 1.9256215893 | 1.9997275907 | [−714903.118, −714903.002] | 102 | 5486 |
| **41** | Figure8 #14 | 2 | 1.9256215893 | 1.9997275907 | [−704287.9, −704285.1] | 102 | 5477 |
| **72** | Figure8 | 2-extra | 1.4891523447 | 1.9103351859 | [−3004150.9, −3004150.1] | 144 | 7628 |
| **105** | Figure8 | 2-extra | −1.5214349763 | −0.1861939657 | [−1.496824e7, −1.496820e7] | 186 | 10453 |
| **162** | Figure8 | 3 | −0.2148698447 | 1.3919169936 | [−8.722121e7, −8.711537e7] | 228 | 13237 |
| **163** | Figure8 | 3 | −0.2148698447 | 1.3919169936 | [−8.461560e7, −8.457573e7] | 228 | 13188 |
| **212** | Figure8 | 3 | −0.1531104329 | 0.1871409000 | [1.314371e6, 1.315306e6] | 258 | 14614 |
| **240** | Figure8 | 3 | 0.9687037240 | 1.3826898658 | [9.724546e5, 9.726907e5] | 270 | 14876 |
| **308** | Figure8 | 3 | −0.7034547031 | −0.2260487624 | [−5.540061e7, −5.530518e7] | 312 | 17234 |
| **309** | Figure8 | 3 | −0.7034547031 | −0.2260487624 | [−4.232306e7, −4.221803e7] | 312 | 16773 |
| **546** | Figure8 | 3 | −1.0321463592 | −0.7971701520 | [−1.633908e9, −1.633051e9] | 402 | 23683 |
| **107** | Figure8 | 4 | −1.2881270252 | 1.9789091064 | [−3680971.55, −3680906.66] | 186 | 10091 |
| **191** | Figure8 | 4 | 1.0428778849 | 1.8164344996 | [−3.846072507e11, −3.846064958e11] | 246 | 13868 |
| **192** | Figure8 | 4 | 1.0428778849 | 1.8164344996 | [−2.472424765e11, −2.472325997e11] | 246 | 13319 |
| **261** | Figure8 | 4 | −1.5032218667 | 1.7602060512 | [−1.328505443e9, −1.328439281e9] | 288 | 15538 |
| **195** | Figure8 | 5 | 1.0039239096 | 1.9112583951 | [−5.2656563e10, −5.2656482e10] | 246 | 13725 |
| **262** | Figure8 | 5 | −1.5032218667 | 1.7602060512 | [−1.3243702e9, −1.3243653e9] | 288 | 15535 |
| **926** | Figure8 | 5 | 0.0442377988 | 1.4502148626 | [−1.3836295e11, −1.3835746e11] | 510 | 28462 |
| **927** | Figure8 | 5 | 0.0442377988 | 1.4502148626 | [−1.0590066e11, −9.7065981e10] | 510 | 27597 |
| **4** | **Moth II (2018 IVa.4.A, Nguyen 출판 증명과 대조)** | 6 | 1.5533640390 | 1.6978110769 | [−87960.2496, −84513.1854] | 28 | 2233 |
| **196** | Figure8 (195의 축척 사본) | 6 | 1.0039239096 | 1.9112583951 | [−3.5035925e10, −3.5008018e10] | 246 | 13235 |
| **313** | Figure8 (312의 짝) | 7 | 1.4466782063 | 1.8991106626 | [−140452259.07, −140448115.69] | 312 | 16580 |
| **353** | Figure8 (352의 짝) | 7 | 0.0976637847 | 1.7652132721 | [−806286443.47, −805966959.56] | 330 | 17622 |
| **511** | Figure8 (510의 짝) | 8 | 0.0254464819 | 1.7706500555 | [−1.8176e7, −1.8132e7] | 390 | 21173 |
| **71** | Figure8 (72의 짝) | 8 | 1.4891523447 | 1.9103351859 | [−4.0759e6, −4.0759e6] | 144 | 7849 |
| **300** | Figure8 | 8 | 1.6489205850 | 1.9187674882 | [−4.2629e7, −4.2624e7] | 306 | 16463 |
| **405** | Figure8 (406의 짝) | 8 | 1.5700407746 | 1.8832800296 | [−5.5501e8, −5.5466e8] | 348 | 19444 |
| **406** | Figure8 (405의 짝) | 8 | 1.5700407746 | 1.8832800296 | [−3.6553e8, −3.6543e8] | 348 | 18739 |
| **352** | Figure8 (353의 짝) | 8 | 0.0976637847 | 1.7652132721 | [−1.0371e9, −1.0368e9] | 330 | 18079 |
| **350** | Figure8 (351의 짝) | 8 | 1.6884715795 | 1.9292467181 | **[+5.3573e7, +5.3648e7]** | 330 | 18102 |
| **351** | Figure8 (350의 짝) | 8 | 1.6884715795 | 1.9292467181 | **[+4.1164e7, +4.1324e7]** | 330 | 17626 |
| **402** | Figure8 (401의 짝) | 8 | −0.1810035779 | 1.9073752058 | [−8.5722e11, −8.5692e11] | 348 | 18818 |
| **401** | Figure8 (402의 짝) | 8 | −0.1810035779 | 1.9073752058 | [−1.3418e12, −1.3415e12] | 348 | 19572 |
| **67** | Figure8 (68의 짝) | 9 | 1.9468497468 | 1.9889900763 | **[+6.6375e5, +6.6376e5]** | 144 | 7857 |
| **68** | Figure8 (67의 짝) | 9 | 1.9468497468 | 1.9889900763 | **[+4.8725e5, +4.8726e5]** | 144 | 7625 |
| **123** | Figure8 (124의 짝) | 9 | 1.9581707629 | 1.9965294371 | [−3.9704e11, −3.9553e11] | 204 | 11068 |
| **124** | Figure8 (123의 짝) | 9 | 1.9581707629 | 1.9965294371 | [−3.9414e11, −3.9381e11] | 204 | 11064 |
| **125** | Figure8 (126의 짝) | 9 | 1.9083422478 | 1.9988341533 | [−3.6748e7, −3.6745e7] | 204 | 10988 |
| **126** | Figure8 (125의 짝) | 9 | 1.9083422478 | 1.9988341533 | [−3.6624e7, −3.6624e7] | 204 | 10986 |
| **193** | Figure8 (194의 짝) | 9 | 1.0956339618 | 1.9683696707 | [−1.5023e8, −1.5023e8] | 246 | 13770 |
| **194** | Figure8 (193의 짝) | 9 | 1.0956339618 | 1.9683696707 | [−9.8921e7, −9.8916e7] | 246 | 13262 |
| **199** | Figure8 (200의 짝) | 9 | 1.9832635912 | 1.9938333393 | [−6.2829e8, −6.2814e8] | 246 | 13326 |
| **200** | Figure8 (199의 짝) | 9 | 1.9832635912 | 1.9938333393 | [−4.9604e8, −4.9603e8] | 246 | 13017 |
| **312** | Figure8 (313의 짝) | 10 | 1.4466782063 | 1.8991106626 | [−1.9016e8, −1.9014e8] | 312 | 17058 |
| **358** | Figure8 (359의 짝) | 10 | −0.7556826022 | 1.9963259328 | [−5.5665e8, −5.5481e8] | 330 | 17810 |
| **403** | Figure8 (404의 짝) | 10 | 1.8543176627 | 1.9629715802 | [−5.3389e9, −5.3383e9] | 348 | 19494 |
| **404** | Figure8 (403의 짝) | 10 | 1.8543176627 | 1.9629715802 | [−3.4958e9, −3.4956e9] | 348 | 18770 |
| **411** | Figure8 (412의 짝) | 10 | 0.8699720400 | 1.9630886224 | [−1.0173e7, −1.0133e7] | 348 | 18796 |
| **412** | Figure8 (411의 짝) | 10 | 0.8699720400 | 1.9630886224 | [−7.7390e6, −7.7371e6] | 348 | 18329 |
| **413** | Figure8 (414의 짝) | 10 | 1.9884821024 | 1.9968306390 | [−3.3452e9, −3.3396e9] | 348 | 18670 |
| **414** | Figure8 (413의 짝) | 10 | 1.9884821024 | 1.9968306390 | [−2.7329e9, −2.7302e9] | 348 | 18317 |
| **7** | Figure8 (6의 축척 사본) | 11 | −0.2775772005 | 1.0870625332 | [−6.219639e6, −6.219639e6] | 42 | 2247 |
| **349** | Figure8 (348의 짝) | 11 | −1.3351515606 | 1.0096758905 | [−3.060423e10, −3.059176e10] | 330 | 17813 |
| **348** | Figure8 (349의 짝) | 11 | −1.3351515606 | 1.0096758905 | [−4.628956e10, −4.628939e10] | 330 | 18491 |
| **324** | Figure8 (323의 짝) | 11 | −1.4367025666 | 1.4191564261 | [−2.786233e8, −2.514292e8] | 318 | 17646 |
| **426** | Figure8 | 11 | 0.2141945430 | 1.9753838021 | [−4.857840e7, −4.856814e7] | 354 | 19371 |
| **510** | Figure8 (511의 축척 사본) | 11 | 0.0254464819 | 1.7706500555 | [−1.853268e7, −1.852333e7] | 390 | 21225 |
| **508** | Figure8 | 11 | −0.9396274126 | 0.7547061955 | [−1.412215e8, −1.411813e8] | 390 | 21013 |
| **507** | Figure8 | 11 | −1.7406309120 | 0.5959631287 | [−8.28420e7, −8.28246e7] | 390 | 21911 |
| **642** | Figure8 (643의 짝) | 12 | 0.4769075721 | 1.3831204796 | **[+8.5147e9, +8.6039e9]** | 432 | 24214 |
| **643** | Figure8 (642의 짝) | 12 | 0.4769075721 | 1.3831204796 | **[+5.6007e9, +5.6040e9]** | 432 | 23314 |
| **444** | Figure8 (443의 짝) | 12 | 0.0406159595 | 1.9688172662 | [−2.967583e11, −2.963881e11] | 360 | 20959 |
| **590** | Figure8 (591의 짝) | 12 | 1.7517122357 | 1.9781519444 | **[+4.4204e7, +4.4673e7]** | 414 | 22756 |
| **591** | Figure8 (590의 짝) | 12 | 1.7517122357 | 1.9781519444 | **[+3.2298e7, +3.3781e7]** | 414 | 22076 |
| **545** | Figure8 (544의 짝) | 13 | −0.4196074291 | 0.8430565063 | [−2.4791e9, −2.4670e9] | 402 | 22886 |
| **688** | Figure8 (689의 짝) | 13 | −0.9748742180 | 1.5560993240 | [−6.5688e9, −6.3615e9] | 444 | 24776 |
| **689** | Figure8 (688의 짝) | 13 | −0.9748742180 | 1.5560993240 | [−4.4650e9, −4.4597e9] | 444 | 23869 |
| **728** | Figure8 (729의 짝) | 13 | 1.6843602179 | 1.9219159302 | [−4.4183e14, −3.3643e14] | 456 | 24312 |
| **729** | Figure8 (728의 짝) | 13 | 1.6843602179 | 1.9219159302 | [−4.4961e14, −3.2856e14] | 456 | 24311 |
| **684** | Figure8 (685의 짝) | 14 | −0.2124429604 | 1.0671041275 | [−6.3823e9, −6.1835e9] | 444 | 26030 |
| **685** | Figure8 (684의 짝) | 14 | −0.2124429604 | 1.0671041275 | [−4.0004e9, −3.8478e9] | 444 | 24868 |
| **687** | Figure8 (686의 짝) | 14 | −0.5902614440 | 0.8345954966 | [−2.7791e10, −2.7782e10] | 444 | 24869 |
| **803** | Figure8 | 14 | −1.9329694643 | 1.9255265584 | **[+5.6804e9, +5.9066e9]** | 474 | 26711 |
| **804** | Figure8 | 14 | −1.6367171820 | 0.4294665993 | **[+1.0975e7, +1.3254e7]** | 474 | 25619 |
| **808** | Figure8 | 14 | 0.2477356345 | 1.5669015415 | [−2.4101e8, −2.3899e8] | 474 | 25778 |
| **811** | Figure8 | 14 | 1.9063912870 | 1.9803030119 | [−1.5529e7, −1.5170e7] | 474 | 25534 |
| **802** | Figure8 | 15 | −1.7622140095 | 1.9567440909 | **[+6.3339e6, +6.4675e6]** | 474 | 26842 |
| **864** | Figure8 (865의 짝) | 15 | −0.2768056223 | 1.9397329820 | [−1.7014e9, −1.6990e9] | 492 | 26493 |
| **865** | Figure8 (864의 짝) | 15 | −0.2768056223 | 1.9397329820 | [−1.6974e9, −1.6971e9] | 492 | 26491 |
| **958** | Figure8 (959의 짝) | 15 | −1.8955233413 | 1.9349853030 | [−1.1467e8, −1.1320e8] | 516 | 27897 |
| **686** | Figure8 (687의 짝) | 15 | −0.5902614440 | 0.8345954966 | [−4.4634e10, −4.4316e10] | 444 | 26034 |
| **698** | Figure8 | 15 | −1.8694019418 | 1.6910258692 | [−4.0457e10, −3.8740e10] | 450 | 25651 |
| **723** | Figure8 (724의 짝) | 16 | −1.2037042996 | 1.6672296553 | [−1.3188e10, −1.3129e10] | 456 | 26475 |
| **724** | Figure8 (723의 짝) | 16 | −1.2037042996 | 1.6672296553 | [−1.4432e10, −1.1882e10] | 456 | 26473 |
| **955** | Figure8 (954의 짝) | 16 | −0.9649675659 | 0.2765075252 | [−1.4130e8, −1.3962e8] | 516 | 27455 |
| **862** | Figure8 (863의 짝) | 16 | 0.9114470256 | 1.8049773774 | [−1.2205e9, −1.2168e9] | 492 | 27677 |
| **863** | Figure8 (862의 짝) | 16 | 0.9114470256 | 1.8049773774 | [−1.2220e9, −1.2133e9] | 492 | 27675 |
| **908** | Figure8 (909의 짝) | 16 | 0.1797901569 | 1.8822417542 | **[+3.5011e8, +3.5793e8]** | 504 | 26953 |
| **909** | Figure8 (908의 짝) | 16 | 0.1797901569 | 1.8822417542 | **[+3.4976e8, +3.6087e8]** | 504 | 26960 |
| **954** | Figure8 (955의 짝) | 17 | −0.9649675659 | 0.2765075252 | [−1.9481e8, −1.9443e8] | 516 | 28303 |
| **935** | Figure8 | 18 | 1.7845442878 | 1.9741987647 | [−5.808294e8, −5.798930e8] | 510 | 28447 |
| **836** | Figure8 | 18 | −1.4631098249 | 1.8127343685 | **[+4.033230e8, +4.072384e8]** | 486 | 28352 |
| **701** | Figure8 (702의 짝) | 18 | −1.9634874474 | 1.9924497998 | [−6.788511e12, −6.736760e12] | 450 | 25404 |
| **644** | Figure8 (645의 짝) | 18 | 1.8555110019 | 1.9938161522 | [−1.274204e9, −1.263277e9] | 432 | 23284 |
| **645** | Figure8 (644의 짝) | 18 | 1.8555110019 | 1.9938161522 | [−9.853922e8, −9.851036e8] | 432 | 22748 |
| **482** | Figure8 (483의 짝) | 18 | −1.2797031166 | 1.9942033770 | [−1.906101e8, −1.905556e8] | 372 | 20357 |
| **483** | Figure8 (482의 짝) | 18 | −1.2797031166 | 1.9942033770 | [−1.864396e8, −1.857200e8] | 372 | 20298 |
| **929** | Figure8 | 19 | 1.7703123609 | 1.9931080719 | [−7.705213e8, −7.639691e8] | 510 | 27578 |
| **940** | Figure8 | 19 | 1.9537168538 | 1.9973908553 | [−8.402137e7, −8.293267e7] | 510 | 27515 |
| **705** | Figure8 (706의 짝) | 19 | 0.3560133350 | 1.9956307899 | [−1.383706e9, −1.379621e9] | 450 | 25124 |
| **706** | Figure8 (705의 짝) | 19 | 0.3560133350 | 1.9956307899 | [−9.189305e8, −9.097144e8] | 450 | 24218 |

**109개 궤도가 4단계를 모두 통과**했습니다(`batch_results` 인증서 109개 + 앞선 release의 row 6 = 카탈로그 110행).
굵은 107행은 1~19차 배치에서 새로 계산한 궤도이고, row 6은 앞선 release 인증, row 2는 조건부 공개값 대조,
row 1·row 4는 출판된 증명과의 대조군입니다. row 1과 row 4를 빼면 **문헌 밖 인증 궤도는 107행**이고, 축척
사본 쌍을 합치면 **고유 66궤도**입니다(11차에서 7=6, 510=511, 348/349, 324는 323이 ④에서 멈춰 단독,
12차에서 642/643과 590/591은 서로의 사본, 444는 443이 ④에서 멈춰 단독, 13차에서 688/689와 728/729는
서로의 사본이고 545는 544가 ④에서 멈춰 단독, 14차에서 684/685는 서로의 사본이고 687은 686의 사본이지만
686은 미실행이라 단독이었는데, 15차에서 686이 인증되어 687과 같은 궤도로 합쳐지고 864/865는 사본 쌍이
**둘 다** 인증, 959가 ④에서 멈춰 958은 단독으로 셉니다. 16차의 723/724·862/863·908/909는 사본 쌍이 **둘 다**
인증되어 각각 한 궤도로 합쳐지고, 16차의 955는 그때 짝 954가 미인증이었으나 17차에서 954가 인증되어 955와 한 궤도로 합쳐집니다. 18차의 644/645와 482/483은 사본 쌍이 **둘 다** 인증되어 각각 한 궤도로 합쳐지고, 701은 짝 702가 ④에서 멈춰 단독으로 셉니다. 19차의 705/706은 사본 쌍이 **둘 다** 인증되어 한 궤도로 합쳐지고, 929·940은 단독으로 셉니다). 그중 row 2를 빼면 **106행이 문헌에 KAM 결과가 없는
궤도**입니다(전체 목록: 2, 6, 10, 11, 34, 35, 36, 37, 40, 41, 67, 68, 71, 72, 105, 107, 123, 124, 125, 126,
162, 163, 191, 192, 193, 194, 195, 196, 199, 200, 212, 240, 261, 262, 300, 308, 309, 312, 313, 350, 351, 352,
353, 358, 401, 402, 403, 404, 405, 406, 411, 412, 413, 414, 511, 546, 926, 927,
7, 324, 348, 349, 426, 507, 508, 510, 444, 590, 591, 642, 643, 545, 688, 689, 728, 729,
684, 685, 687, 803, 804, 808, 811,
802, 864, 865, 958, 686, 698,
723, 724, 955, 862, 863, 908, 909, 954,
935, 836, 701, 644, 645, 482, 483,
929, 940, 705, 706). row 1은 이미 출판된 Figure-8 증명에 대한 회귀 대조군, row 4는 Nguyen의
출판된 Moth II 증명(Zenodo 24237402)과의 대조, row 2는 2026-11에 공개된 **조건부**(동료심사 없음) 값과의
구현 검증입니다. **"세계 최초" 주장은 하지 않습니다** — 같은 방법으로 Nguyen이 row 4·88을 먼저 닫았고,
우리 결과도 동료심사를 거치지 않았습니다.

### 4.2 실패 42행과 원인 — 41행은 ④ twist 정지(대부분 det D 구간이 0을 걸침, 나머지는 3차 jet 폭·근포물선), 1행(153)은 ① Krawczyk (927·313은 이후 배치에서 인증되어 빠졌습니다)

| row | 배치 | 실패 원인 | 근거 수치 |
|---|---|---|---|
| 39 | 1 | 1:-1/포물선 경계 | s₂ = 1.9999999997, 2차 나눗셈 1.7e−5, det D ±2.4e16 |
| 3 | 1 | 근접 조우 + 근포물선 | r_min 0.0083, 3차 jet 3e5, s₂ = 1.999881 |
| 9 | 1 | 근접 조우 | r_min 0.029, 3차 jet 5.5e6, det D ±1.19e12 |
| 38 | 2 | 근포물선 | s₂ = 1.9999983434 (여유 1.7e−6), det D ±1.06e12 |
| 33 | 2 | 근포물선 + 큰 3차 jet | s₂ 여유 1.6e−4, 균일 3차 반경 0.01, det D ±2.2e8 |
| 160 | 3 | 큰 3차 jet | 스펙트럼은 여유 큼(s₂ = 1.1702, 여유 0.83, 2차 나눗셈 0.400), 균일 3차 반경 **6.94**, det D ±2.1e9 |
| 161 | 3 | 큰 3차 jet (160의 짝) | s₂ = 1.1702, 균일 3차 반경 0.36, det D ±1.25e12 |
| 8 | 6 | 근접 조우 (3차 jet 상대 폭) | r_min 0.0059, 3차 jet 중앙 상대 반폭 **2.4e+5**, det D ±4.73e24 |
| 13 | 6 | 근접 조우 (3차 jet 상대 폭) | r_min 0.0067, 3차 jet 중앙 상대 반폭 **9.6e+4**, det D ±1.03e27 |
| 16 | 6 | 근접 조우 (3차 jet 상대 폭) | r_min 0.0119, 3차 jet 중앙 상대 반폭 **1.5e+4**, det D ±2.25e19 |
| 32 | 7 | 근접 조우 (3차 jet 상대 폭) | r_min 0.0032, 3차 jet 중앙 상대 반폭 **2.2e+8**, det D ±1.97e32 |
| 17 | 7 | 근접 조우 (3차 jet 상대 폭) | r_min 0.0031, 3차 jet 중앙 상대 반폭 **5.5e+7**, det D ±7.84e33 |
| 154 | 9 | 근포물선 (2번째 쌍) | s₂−2 = 1.0e−8, 3차 jet 중앙 상대 반폭 3.8e−10(정상), `uniform_cubic_radius 0.0`, det D ±4.22e13 |
| 155 | 9 | 근포물선 (2번째 쌍) | s₂−2 = −6.0e−10, jet 2.2e−9, det D ±2.65e13 |
| 335 | 9 | 근포물선 (2번째 쌍) | s₂−2 = 3.8e−7, jet 1.9e−10, det D ±4.92e12 |
| 334 | 9 | 근포물선 (2번째 쌍) | s₂−2 = −3.7e−7, jet 1.4e−10, det D ±1.28e13 |
| 153 | 9 | ① Krawczyk | 사슬은 1e−28에서 닫힘(편차 1.5e−30), defect 3.91e−3, K/r 9.85e+06(r=1e−35)·9.85e+09(1e−34)·9.85e+05(1e−33) — 반경으로 회복되지 않음 |
| 151 | 10 | 3차 jet 폭 (조우 아님) | r_min·\|E\| = 0.40, 3차 jet 중앙 상대 반폭 **1.6e−4**, `uniform_cubic_radius 0.0`, det D ±5.80e15. 스펙트럼 여유는 8.7e−3로 이번 배치 실패 행 중 가장 넓음 |
| 359 | 10 | 3차 jet 폭 (358의 축척 사본) | 358과 s₁·s₂·③ 간격이 10자리까지 같은데 jet 중앙 상대 반폭이 **3.55e−7**(358은 7.8e−11) → det D [−7.38e9, +6.48e9] 대칭(358은 [−5.57e8, −5.55e8]로 닫힘) |
| 54 | 11 | 3차 jet 폭 (Intermediate_Moth, ρ = 0.0102) | 3차 jet 중앙 상대 반폭 **2.64e+4**, det D [−5.4248e29, +5.4248e29] **정확히 대칭**(`uniform_cubic_radius 0.0`), 스펙트럼 여유 0.215 |
| 91 | 11 | 3차 jet 폭 (Intermediate_Moth, ρ = 0.0116) | jet 7.48e+3, det D [−7.9495e25, +7.9495e25] 정확히 대칭, 여유 1.308 (이번 배치에서 가장 넓음) |
| 323 | 11 | 3차 jet 폭 (324의 축척 사본) | 324와 s₁·s₂·③ 간격이 10자리까지 같은데 jet 중앙 상대 반폭 1.57e−6(324는 2.42e−7) → det D [−4.3385e9, +3.5041e9]. **상대 폭 18.8 대 324의 0.103** |
| 321 | 11 | 3차 jet 폭 | jet 2.02e−4(최악 9.50e−2), det D [−1.0419e15, +1.0419e15] 대칭, 여유 0.347 |
| 624 | 14 | ④ twist 정지 (det D가 0을 걸침) | 여유 0.0188(배치 최저), 3차 jet 중앙 상대 반폭 2.9e−4, det D [−1.0694e19, +1.0694e19] **0 포함** |
| 959 | 15 | ④ twist 정지 (det D가 0을 걸침, 짝 958은 인증) | 여유 0.0650, 3차 jet 중앙 상대 반폭 2.1e−6, det D [−2.825e8, +9.840e7] **0 포함**(상대 폭 4.14). 같은 s·α의 사본 958은 det D [−1.147e8, −1.132e8]로 인증 |
| 236 | 16 | ④ twist 정지 (det D가 0을 걸침) | Intermediate_Moth, ρ = 0.0263, 스펙트럼 여유 **0.0271**(배치 최저), r_min 0.0193, 3차 jet 중앙 상대 반폭 **4.8e−01**, det D [−9.925e18, +9.925e18] **0 포함**(상대 폭 4.4e+06). ①②③은 통과 |
| 879 | 17 | ④ twist 정지 (det D가 0을 걸침, 스펙트럼 여유는 큼) | Figure8, 여유 **0.631**, 3차 jet 중앙 상대 반폭 8.2e−3, ③ 최소 각 간격 3.51e−2, det D [−3.7101e16, +3.7101e16] **0 포함**. ①②③ 통과 |
| 664 | 17 | ④ twist 정지 (665의 사본, 둘 다 정지) | 665와 s₁·s₂가 15자리까지 같고 여유 0.526, jet 2.3e−3, det D [−2.4230e11, +2.2568e11] **0 포함** |
| 665 | 17 | ④ twist 정지 (664의 사본, 둘 다 정지) | jet 4.4e−3, det D [−2.7589e11, +2.5926e11] **0 포함**. ③ 최소 각 간격 1.69e−3로 배치 최소 |
| 283 | 17 | ④ twist 정지 (Intermediate_Moth) | ρ = 0.0321, 여유 0.487, 3차 jet 중앙 상대 반폭 1.1e+1, det D [−6.4928e14, +6.4928e14] **0 포함** |
| 904 | 17 | ④ twist 정지 (905의 사본, 둘 다 정지) | Intermediate_Moth, ρ = 0.0237, 여유 0.291, jet 1.1e+2, det D [−8.2569e19, +8.2569e19] **0 포함** |
| 905 | 17 | ④ twist 정지 (904의 사본, 둘 다 정지) | jet 1.1e+3, det D [−3.1661e22, +3.1661e22] **0 포함** |
| 856 | 17 | ④ twist 정지 (Intermediate_Moth, 조우 궤도) | ρ = 0.0110, 여유 1.335(배치 최대), r_min 0.0085, 3차 jet 중앙 상대 반폭 **4.4e+5**, det D [−6.0758e31, +6.0758e31] **0 포함** — 누적 최대 대칭 외피 |
| 702 | 18 | ④ twist 정지 (701의 축척 사본, 사본이 갈린 5번째 사례) | 701과 s₁·s₂·③ 간격이 10자리까지 같고 여유 7.55e−3, 3차 jet 중앙 상대 반폭 9.9e−7(701은 4.5e−8), det D ±4.3210e12 **0 포함**. 701은 같은 스펙트럼으로 인증 |
| 249 | 19 | ④ twist 정지 (250의 사본, 둘 다 정지) | Figure8, 여유 5.35e−3, ③ 최소 각 간격 **7.90e−4**(2:2 근공명 (−2,−2); 인증 행 중 403/404 다음으로 작음), 3차 jet 중앙 상대 반폭 6.5e−7, det D [−1.9825e14, +1.9386e14] **0 포함**. ①②③ 통과 |
| 250 | 19 | ④ twist 정지 (249의 사본, 둘 다 정지) | 249와 s₁·s₂·③ 간격이 16자리까지 같고 여유 5.35e−3, 3차 jet 중앙 상대 반 폭 4.8e−6(7.3배 큼), det D [−7.2619e15, +7.2588e15] **0 포함**. 외피 폭 1.45e16로 249의 37배 |
| ~~313~~ | 6→7 | **7차에서 CERTIFIED** (① 사슬 폭 1e−30→1e−29 재계획, 스텝 16,580개 중 0개 변경) | §5.7 |

**18차의 정지 1행은 사본 대조가 가장 선명한 사례**입니다(§5.18). 702는 인증된 701의 뉴턴 축척 사본으로
s₁ −1.9634874474, s₂ 1.9924497998, ③ 최소 간격 1.38e−2가 10자리까지 같고 ①②③도 똑같이 통과합니다.
갈린 것은 `finish`가 낸 3차 jet의 봉인 폭입니다 — 701 4.5e−8 대 702 9.9e−7(22배) — 그 결과 det D가
701은 [−6.7885e12, −6.7368e12]로 닫히고 702는 ±4.3210e12로 0을 안습니다. 같은 배치의 다른 두 사본 쌍
(644/645, 482/483)은 둘 다 인증되어, **사본의 ④는 판정이 같을 수도 갈릴 수도 있고 갈리는 조건은 jet
봉인 폭**이라는 17차의 관측을 세 쌍이 함께 보탭니다.

**19차의 정지 2행(249·250)은 사본 쌍이 함께 멈춘 경우**이고 원인은 ③ 간격이 아니라 ④ 외피입니다(§5.19). 두 행은
인증된 705/706처럼 s₁·s₂·③ 간격이 16자리까지 같지만, 3차 jet 중앙 상대 반폭이 6.5e−7과 4.8e−6(7.3배), det D 외피
폭이 3.92e14와 1.452e16(37배)으로 벌어져 둘 다 0을 안습니다. 스펙트럼은 2:2 근공명(−2,−2)에 가까워 ③ 최소 각
간격이 7.90e−4로 작습니다(③은 통과). 같은 배치의 705/706은 jet 폭 3.2배·det D 상대 폭 3.4배 차이로 둘 다
인증됐습니다.

**17차의 일곱 정지는 여섯 번째·일곱 번째 모드**입니다(§5.17). 879·664·665는 Figure8이고 스펙트럼 여유가
0.526~0.631로 14~16차의 인증 행(0.195~1.035)과 같은 범위인데도 ④가 닫히지 않았습니다 — 이 세 행은
**여유가 아니라 3차 jet 봉인 폭**이 원인이며, 664/665는 사본 쌍이 **둘 다** 정지한 첫 사례입니다(323/324,
443/444, 958/959는 갈렸습니다). 283·904·905·856은 Intermediate_Moth의 조우 계열로, 236(16차)·54·91(11차)과
같은 (가) 모드입니다 — 856은 3차 jet 중앙 상대 반폭 4.4e+5로 236의 4.8e−1보다 여섯 자릿수 크고 det D 외피도
±6.08e31로 누적 최대입니다. 반대로 954는 **인증된 955의 사본**이라 ④가 그대로 닫혔습니다.

**9차의 154·155·335·334는 세 번째 실패 모드**입니다(§5.9). 세 행 모두 r_min 0.51~0.61의 조우 없는 궤도이고
3차 jet 중앙 상대반폭이 1.4e−10~2.2e−9로 인증된 행들과 같습니다. 그런데도 det D 구간이 ±10¹²~10¹³로 대칭입니다
— 2번째 쌍의 회전각이 α₂ ≈ 3e−6이라 ④의 나눗셈 (2−2cos α₂) ≈ 1e−11이 분모에 들어가, jet가 정상이어도
det D의 절대 폭이 커지기 때문입니다. 즉 **④의 실패는 (가) 조우 jet 붕괴, (나) 큰 3차 반경, (다) 근포물선 분모**
세 가지로 나뉘고, 9차는 (다)를 처음로 수치로 분리해 기록했습니다(154는 ①②③ 통과, jet 정상, ④만 실패).

160·161은 ρ가 0.43으로 작지 않고 스펙트럼 여유도 충분한데(§3.4의 예고와 같은 형태) **균일 3차 반경**이
커서 det D 구간이 0을 걸칩니다. 160/161이 ④에서 갈린 것과 162/163이 닫힌 것은 같은 영역·같은 교차수(228)의
짝이 4단계에서 어떻게 갈리는지 보여 줍니다.

**10차의 151·359는 네 번째 실패 모드**이고, ④가 **스펙트럼 여유가 충분한데도 jet 봉인 폭 하나로 갈리는**
경우입니다(§5.10). 151은 여유 8.7e−3, 359는 3.7e−3로 둘 다 인증 행들과 같은 자릿수인데, 3차 jet 중앙 상대
반폭이 1.6e−4·3.5e−7입니다. 결정적인 것은 **359가 358의 축척 사본**이라는 점입니다 — 두 행의 s₁·s₂와 ③의
최소 각 간격이 10자리까지 같고 `T·|E|^{3/2}`도 일치하는데, 358은 닫히고 359는 닫히지 않습니다. 즉 ④의
성패는 궤도의 성질만으로 정해지지 않고, **같은 궤도를 어느 단면·어느 스텝 사슬로 지나며 3차 jet을 얼마나
좁게 봉인했는가**에 달려 있습니다. 10차 10행의 (스펙트럼 여유)/(3차 jet 중앙 상대반폭) 비는 닫힌 행
2.0e6(414)·4.3e6(413)·2.3e5(411)·3.2e7(404)·3.0e8(312)·1.3e7(403)·4.7e7(358)·2.6e5(412) 대
막힌 행 1.0e4(359)·54(151)로 갈렸습니다 — 기록된 경계는 1e4와 2e5 사이입니다.

**11차의 54·91·323·321은 다섯 번째 실패 모드이자, ④의 판정 기준을 바꾼 사례**입니다(§5.11). 네 행 모두
①②③을 통과했고 스펙트럼 여유도 0.215~1.308로 넉넉합니다(91은 이번 배치 최대). 그런데 det D 구간이 0을
걸칩니다 — 54·91·321은 **정확히 대칭**(±값), 323은 [−4.34e9, +3.50e9]. 이 넷을 인증된 8행과 가르는 값은
**det D 구간의 상대 폭**입니다: 인증 4.4e−9~0.103 대 실패 18.8·2.5e7·(대칭이라 비율 없음) 2행.
특히 323은 **324의 축척 사본**인데(358/359와 같은 구조) jet 중앙 상대반폭이 6.5배 커서 ④가 갈렸고,
deg-3 jet 열만 보면 323의 1.57e−6이 인증된 508의 1.01e−6과 겹쳐 **단독 지표로는 부족**합니다.
54·91은 둘 다 `Intermediate_Moth` 영역이고 ρ가 0.010~0.012로 2차 스크리닝 문턱(ρ ≥ 0.01) 바로 위입니다
— 저 ρ 행은 여유가 커도 ④가 닫히지 않는다는 것이 이번 배치의 관측입니다.

6차의 8·13·16은 **다른 실패 모드**입니다(§5.6). 스펙트럼 여유는 5e−2~1.3e−1로 충분하고 ②③은 여유 있게 통과했지만,
근접 조우(r_min 0.006~0.012)를 지나는 궤도라 **3차 jet 자체의 상대 폭**이 1e+4~1e+5로 무너집니다. det D 구간이
±(10¹⁹~10²⁷)로 대칭이 되어 부호를 정할 수 없습니다(참값이 아니라 구간 폭이 문제).

**927은 이 표에서 빠졌습니다.** 4차 배치에서 ①이 사슬 폭(1e−30) 때문에 거절된 행으로, 궤도의 결합이 아니라
계획 파라미터의 문제였습니다. 5차 배치에서 폭을 1e−29로 넓혀 재계획·재빌드해 ①②③④를 모두 닫았습니다(§5.5).

### 4.3 교차 검증

* **row 1**: 배포 HHT6 인증서와 같은 값(s = −0.5951933350 / 1.9971999642, det D = [−15.3030793165967,
  −15.3030793165821], syzygy `213213`, 계획 파일 바이트 동일).
* **row 2**: 공개 조건부 값 twist det ≈ −1230.0886 ± 2.6e−4 를 우리 구간 [−1230.1162, −1230.0610]이 포함.
* **짝 구조**: 34/35, 36/37, 40/41, 10/11이 같은 s를 주고 det D는 0.5% 이내로 일치합니다
  (같은 해의 다른 단면이므로 스펙트럼은 같고 twist 수치는 계산 경로에 따라 조금 다름).
* **스크리닝↔인증서**: 8개 기존 + 9개 신규 = 17행에서 s₁·s₂·α·ρ 일치(§2.3, §3.5).

---

## 5. 3·4·5·6차 배치 결과 (2026-12-15)

### 5.1 요약

스크리닝이 남긴 후보에서 9행을 실행했습니다. 2026-12-14에 7행이 4단계를 모두 닫았고, 12-15에 160·161의
④가 미완으로 확정됐습니다.

| row | 영역 | 판정 | ① | ② | ③ | ④ | 교차 | 스텝 | Krawczyk 비율 | 균일 3차 반경 |
|---|---|---|---|---|---|---|---|---|---|---|
| **212** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 258 | 14614 | 5.1e−7 | 84.6 |
| **309** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 312 | 16773 | 1.7e−7 | 12.4 |
| **308** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 312 | 17234 | 7.9e−8 | 0.099 |
| **160** | Figure8 | **FAILED** | PASS | PASS | PASS | FAIL | 228 | 12873 | 1.4e−5 | 6.94 |
| **161** | Figure8 | **FAILED** | PASS | PASS | PASS | FAIL | 228 | 12833 | 7.5e−5 | 0.36 |
| **546** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 402 | 23683 | 7.0e−8 | 92.7 |
| **240** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 270 | 14876 | 3.2e−8 | 0.91 |
| **162** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 228 | 13237 | 1.5e−8 | 0.33 |
| **163** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 228 | 13188 | 1.5e−8 | 1.97 |

7/9가 4단계를 통과했습니다. 546은 이 프로젝트에서 가장 긴 궤도(402교차 · 23,683 스텝)이고,
212·308·309·546의 s₂가 모두 0.19~0.80 범위에 있어 포물선 경계(±2)와 멀지만, **④는 s₂ 여유가 아니라
"스펙트럼 여유 × 3차 jet 반경"의 곱**으로 갈립니다(160·161이 그 증거).

### 5.2 실행 비용 (4 vCPU)

3차 배치 9행 합계 **139,311 스텝**, 벽시계 시간으로 약 4시간 40분(행별 38 s~400 s, 546은 단일 행 400 s 초과로
호출을 나누어 재개)이었습니다. 160·161을 배치에서 돌리면서 실행기를 한 군데 고쳤습니다(§5.3).

### 5.3 실행기 변경 1건

`batch_prove.py`의 캐시 완료 판정을 `lines > jet_steps()` → `lines >= jet_steps()` 로 바꿨습니다(캐시 헤더
한 줄을 스텝으로 세어 마지막 스텝이 늘 미완으로 판정되던 버그). 산술·인증서 생성 경로는 건드리지 않았고,
160·161의 실패는 이 수정 뒤에도 그대로 재현됩니다.

### 5.4 4차 배치 결과 (2026-12-15)

Duet 분담 15개(`508, 545, 544, 687, 686, 955, 954, 685, 684, 348, 349, 879, 642, 643, 323`)와 그 **짝(같은 T\*·같은 스펙트럼)**, 1~3차에서 이미 실행·실패한 행을 제외한 뒤 스크리닝 순위에서 5행을 골라 2개 레인으로 돌렸습니다(시간 한도 때문에 8~10행 대신 5행).

| row | 영역 | 판정 | ① | ② | ③ | ④ | 교차 | 스텝 | Krawczyk 비율 | 균일 3차 반경 |
|---|---|---|---|---|---|---|---|---|---|---|
| **261** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 288 | 15,538 | 2.0e−7 | 23.5 |
| **191** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 246 | 13,868 | 1.0e−8 | 82.9 |
| **192** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 246 | 13,319 | 4.4e−7 | 17.5 |
| **107** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 186 | 10,091 | 7.0e−8 | 0.035 |
| 927 | Figure8 | **FAILED** (4차) → 5차에서 CERTIFIED | FAIL | – | – | – | – | 27,597(링크 27,341에서 거절) | – | – |

4/5가 4단계를 통과했습니다. 261·191·192의 s₂ 여유는 0.240 / 0.184 / 0.184로 스크리닝 예측(0.240 / 0.184 / 0.184)과
그대로 맞았고, 107은 여유가 0.021로 가장 좁았는데도 det D가 폭 65로 닫혔습니다(균일 3차 반경 0.035이 작은 덕).
191·192는 짝이라 스펙트럼이 정확히 같고(s₁ = 1.0428778849, s₂ = 1.8164344996), det D는 −3.846e11과
−2.472e11로 35% 차이가 납니다 — 같은 해의 다른 단면이라 스펙트럼은 같고 twist 값은 단면에 따라 갈리는 사례입니다.

**927 — 계획 폭 초과로 ① 미완(4차 시점).** 27,597스텝 계획과 전체 캐시는 정상으로 생성됐고 사슬도 27,341번째 링크까지 통과했지만,
그 링크의 국소 편차가 **1.051e−30**으로 계획의 사슬 폭(`--width 1e−30`)을 넘어 `verify.py`가 거절했습니다.
5차 배치에서 `--width 1e-29`로 재계획·재빌드해 ①을 닫았습니다(§5.5).
계획만 끝났던 행: **262**(15,538스텝)·**926**(28,462스텝) — 둘 다 5차에서 4단계를 닫았습니다(§5.5).
미착수: 195·196·804·808·664·665·688·689 — 195는 5차에서 인증했고 나머지는 `batch_results/`에 계획이 없습니다.

**스텝당 원가 (실측).** 캐시 한 줄이 45.5 KB(스텝당), build가 레인당 워커 2개로 0.22 s/스텝, 4코어 전체 처리량은
약 8.8 스텝/초였습니다. CPU 원가로는 ≈0.45 CPU·s/스텝으로, 3차 배치의 실효 0.12 s/스텝(워커 4)과 같은 값입니다.
그래서 6시간 창에 들어가는 양은 약 7~8만 스텝이고, 4차에서는 52,816스텝(4행)+927의 27,597스텝을 돌렸습니다.

### 5.5 5차 배치 결과 (2026-12-15, 10:48~13:57)

4차에서 남긴 **927(재계획)·262·926**에 여유분으로 **195**를 더해 4행을 2레인(레인당 워커 2)으로 돌렸습니다.
**4행 전부 4단계를 닫았습니다.**

| row | 영역 | 판정 | ① | ② | ③ | ④ | 교차 | 스텝 | Krawczyk 비율 | 균일 3차 반경 |
|---|---|---|---|---|---|---|---|---|---|---|
| **927** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 510 | 27,597 | 5.9e−7 | 39.0 |
| **262** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 288 | 15,535 | 1.3e−7 | 74.9 |
| **926** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 510 | 28,462 | 2.7e−8 | 49.6 |
| **195** | Figure8 | **CERTIFIED** | PASS | PASS | PASS | PASS | 246 | 13,725 | 9.2e−8 | 1.22 |

**927 — 재계획의 성격.** `--width 1e-29`로 계획한 사슬은 **스텝 위치가 1e−30 계획과 하나도 다르지 않습니다**
(27,597개 중 0개 상이, h₀ = 0.024570757181406336 동일). 계획기에서 폭은 스텝 크기 결정의 한 항으로만 들어가고
이 궤도에서는 다른 항(꼬리 부등식·0.075 상한)이 구속했기 때문입니다. 따라서 5차의 ①은 **같은 사슬에 링크 허용치를 1e−30에서 1e−29로(10배)**
준 것이고, 산술·상자 반경(1e−35)·스텝은 4차와 완전히 같습니다. 인증서의 `chain_width`도 이 행만 1e−29로 기록되어 있습니다
(다른 26행은 모두 1e−30).

**짝 구조 재확인.** 926/927은 짝이라 스펙트럼이 정확히 같고(s₁ = 0.04423779876226532,
s₂ = 1.450214862581157), det D는 −1.384e11과 −1.059e11로 24% 차이가 납니다. 262도 짝 261과 스펙트럼이 같고
(s₁ = −1.5032218667, s₂ = 1.7602060512) det D는 −1.3244e9 대 −1.3285e9로 0.3% 차이입니다. 195는 이번 배치에서
가장 좁은 det D 폭(81,000, 상대 1.5e−6)을 주었고(s₁ = 1.0039239096은 0에 가까운 값이지만 |s| < 2라 타원),
균일 3차 반경도 1.22로 작아 여유 있는 통과였습니다.

**927의 ④ 폭.** det D = [−105,900,662,991.58, −97,065,981,311.58]로 폭 8.83e9(상대 8.5%)입니다. 부호는 확정이라 PASS지만,
이 배치에서 가장 넓은 상대 폭입니다(926은 5.5e6, 262는 4.9e3, 195는 8.1e4). 원인은 510교차·27,597스텝의 긴 사슬에서
누적된 jet 폭이 정규형의 조건수로 증폭된 것으로, 같은 이유로 row 10(§6.2)이 독립 ④에서 미확정이 되었습니다.

**비용.** 85,319스텝을 2레인·레인당 워커 2로 돌려 **10:48~13:57(약 3시간 10분, 재계획·캐시 재생성·4단계·인증서 포함)**이었습니다.
실효 처리량은 약 9.5 스텝/초로 4차와 같고, 262는 11:52에 빌드가 끝나 11:57에 인증되었습니다.

---

### 5.6 6차 배치 결과 (2026-12-15, 15:40~18:20) — 2018 선형안정 논문이 매핑되는 행

`out/stability_2018_assessment.md`가 Dmitrašinović·Hudomal·Shibayama·Sugita, *J. Phys. A* **51** (2018) 315101,
표 2의 선형안정 21개 중 **11개를 카탈로그 행으로 특정**했습니다(두 안정성 각이 상대 1e−3 이내로 일치하고 2등 후보와
10배 이상 벌어지는 것만 채택). 그중 미인증 7행 **4·8·13·16·17·21·32**와, 1차 배치에서 ④만 실패한 **row 3(IVb.3.A
butterfly III)**을 6차 대상으로 삼았습니다. 실행 묶음은 계획 스텝을 먼저 계산해 정했습니다(§7의 plan 0.022 s/step,
build 0.09 s/step).

| row | 영역 (2018 라벨) | 판정 | ① | ② | ③ | ④ | 교차 | 스텝 | Krawczyk 비율 | 균일 3차 반경 | 3차 jet 중앙 상대 반폭 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **4** | Intermediate_Moth (IVa.4.A moth II) | **CERTIFIED** | PASS | PASS | PASS | PASS | 28 | 2,233 | 4.1e−6 | 1.01 | 9.1e−6 |
| **8** | Schubart_S (VIIb.7.A) | FAILED | PASS | PASS | PASS | **FAIL** | 46 | 5,332 | 1.5e−5 | 0.053 | 2.4e+5 |
| **13** | Intermediate_Moth (VIIb.9.A) | FAILED | PASS | PASS | PASS | **FAIL** | 58 | 5,837 | 7.2e−6 | 0 | 9.6e+4 |
| **16** | Broucke (II.11.A bumblebee) | FAILED | PASS | PASS | PASS | **FAIL** | 66 | 4,857 | 1.6e−2 | 0.67 | 1.5e+4 |
| **196** | Figure8 (195의 축척 사본) | **CERTIFIED** | PASS | PASS | PASS | PASS | 246 | 13,235 | 2.6e−6 | 6.52 | 1.6e−6 |
| **313** | Figure8 (312의 짝) | FAILED | **FAIL** (사슬 링크 139, 편차 1.043e−30 > 1e−30) | — | — | — | — | 16,580 (계획 완료; 캐시는 정리함) | — | — | — |
| 3 | Schubart_S (IVb.3.A butterfly III) | FAILED (재도전) | PASS | PASS | PASS | **FAIL** | 24 | 3,386 | 2.2e−4 | 0 | 1.2e+2 |

**row 4 — Moth II는 출판된 증명과의 대조군이 되었습니다.** 28교차·최소 분리 r_min = 0.0497로, Nguyen의 Moth II
증명(Zenodo 24237402, “28-syzygy orbit … minimum separation 0.05”)과 같은 궤도입니다. 세 방향으로 맞아떨어집니다.

| 수치 | Nguyen (출판) | 우리 인증서 | 우리 독립 ④ (verify_twist) |
|---|---|---|---|
| det D | 인증 구간 [−89587, −82887], 고정밀값 −86236.716 | **[−87960.2496, −84513.1854]** → 그의 구간에 **포함** | −86236.7175 ± 1.73e3 |

우리 인증서 구간은 그의 출판 구간보다 2배 가까이 좁고(상대 폭 4.0% 대 7.8%), 그 안에 들어갑니다. 독립 검증기의
중심값 −86236.7175는 그의 고정밀값 −86236.716과 상대 1.7e−8로 일치합니다(출판값의 인쇄 자릿수 안). 즉 row 4는
"새 궤도"가 아니라 **출판된 KAM 증명을 다른 엔진·다른 정규형 구현으로 재현한 독립 확인**이고, 문서·README 모두 그렇게 적었습니다.

**row 3 재도전 — 두 손잡이를 모두 시험했고, 둘 다 닫히지 않았습니다.**

1. **사슬 폭(`--width`)**: 1e−30과 1e−33으로 각각 계획해 보니 스텝 엔트리 **3,386개 중 3,386개가 값까지 같고**(위치·스텝 크기 문자열 동일) h₀도
   동일합니다(0.026315711617817147). 폭은 스텝 크기 결정의 한 항으로만 들어가고 이 궤도에서는 다른 항이 구속하므로,
   폭을 조이는 것은 **산술을 바꾸지 않습니다**(927에서 확인한 성질이 재현됨).
2. **상자 반경(`verify.py`의 radius)**: 1e−35는 거절되어 사다리가 1e−37로 내려갔고, 1e−42는 **Krawczyk 검사 자체가
   거절**했습니다(`Rejected: Krawczyk`). 즉 이 궤도가 받는 가장 좁은 상자는 1e−37이고, 그 이상 좁히는 것은
   존재성 단계를 깨뜨립니다.

그 상태에서 3차 jet의 중앙 상대 반폭은 **1.2e+2**(80개 계수)이고 det D 구간은 ±3.04e16로 대칭입니다. 부호를 정하려면
이 상대 폭을 약 **15자릿수** 낮춰야 하는데, 위 두 손잡이는 0자릿수·0자릿수를 제공합니다. s₂ = 1.999881(여유 1.2e−4)로
근포물선이기도 해서, **기존 엔진 파라미터 범위 안에서는 ④가 닫히지 않는다**고 결론합니다. 필요한 것은 조우 구간
다중 사격·조각 세분화로 3차 jet의 절대 폭을 줄이는 구조 변경입니다(§8).

**④의 경험적 판정 규칙 (인증서 40개 자료).** ④는 두 조건을 동시에 만족할 때만 닫힙니다.

| 조건 | 값 | 근거 행 |
|---|---|---|
| (a) 스펙트럼 여유 2 − max|sᵢ| | > 약 2e−4 | 40/41은 2.7e−4로 통과, 33(1.6e−4)·3(1.2e−4)·38(1.7e−6)·39(3e−10)은 실패 |
| (b) 3차 jet 중앙 상대 반폭 | < 약 1e−4 | 4(9e−6)·196(1.6e−6)·212(3.3e−5) 통과 / 160(1.5e−4)·161(2.6e−4)·16(1.5e+4)·13(9.6e+4)·8(2.4e+5) 실패 |

(a)는 스크리닝에서 float로 미리 알 수 있고(§2.3의 s₂ 여유와 같은 양), (b)는 ①(빌드+검증) 뒤에 jet 파일에서 바로 잴 수 있습니다. 빌드 전에
알 수 없는 것이 한계이지만, **①이 끝난 시점에서 ④를 돌리기 전에 결과를 예측**할 수 있어 실패 행에 finish를 돌리는
낭비를 없앨 수 있습니다. 160·161은 (b) 경계(1e−4)에 걸린 사례로, 규칙이 경험적임을 보여 줍니다.

**2018 표 2와의 대조 (새 4행).** 우리 ②의 α는 2018이 인쇄한 ν와 인쇄 자릿수 안에서 일치합니다.

| 2018 라벨 | ν₁ | ν₂ | row | 우리 α₁ | 우리 α₂ | 상대 편차 |
|---|---|---|---|---|---|---|
| IVa.4.A moth II | 0.108451 | 0.0886311 | 4 | 0.108450610774 | 0.088631031901 | 3.6e−6, 7.7e−7 |
| VIIb.7.A | 0.27753 | 0.0360425 | 8 | 0.277530096272 | 0.036042329335 | 3.5e−7, 4.7e−6 |
| VIIb.9.A | 0.216455 | 0.0584561 | 13 | 0.216454879123 | 0.058456856155 | 5.6e−7, 1.3e−5 |
| II.11.A bumblebee | 0.137149 | 0.0325135 | 16 | 0.137148430657 | 0.032507414790 | 4.2e−6, 1.9e−4 |

이로써 2018 표 2와 교차 확인된 카탈로그 행은 **8행**(1·2·3·4·6·8·13·16)이고, 17·21·32는 아직입니다.

**비용과 실행 사고.** 6차에서 계획한 스텝은 4·8·13·16·196·313 여섯 행 합계 **48,074스텝**이고, 15:40~18:20에
계획·빌드·검증·인증서·독립 ④를 마쳤습니다. 세 가지를 사실대로 남깁니다.

* **row 32는 인증하지 않았습니다.** 계획(10,867스텝)까지 만들었지만, 빌드 중 같은 행에 두 프로세스가 동시에 캐시를
  쓰는 실행 사고가 있어(레인 스크립트에 같은 행을 두 번 넘김) 캐시를 폐기했습니다. 인증서 없음 = 미판정이며,
  다음 배치에서 깨끗하게 다시 빌드합니다.
* **row 313은 ①에서 멈췄습니다.** 링크 139에서 편차 1.043e−30이 계획 폭 1e−30을 넘었습니다(927과 같은 조건).
  927처럼 폭 1e−29로 재계획하면 사슬이 동일하므로 재빌드만 하면 되지만, 16,580스텝 재빌드는 다음 배치로 넘겼습니다.
* **17·21은 시간 한도로 실행하지 않았습니다.** 둘 다 ν₂ = 0.0089·0.0039로 근포물선(조건 (a) 경계)이라 ④ 전망이 낮고,
  스텝이 9,244·약 10,500이라 6차 창에 넣으면 196·313을 못 돌립니다.

---

### 5.7 7차 배치 결과 (2026-12-15 18:20~00:10) — 사슬 폭 재계획 + 2018 미실행 행 + 후보 풀

6차가 남긴 1~2순위(313·32)와, 2018 대조를 끝내기 위한 17, 후보 풀에서 고른 353을 2레인(레인당 워커 2)으로 돌렸습니다.

| row | 영역 (2018 라벨) | 판정 | ① | ② | ③ | ④ | 교차 | 스텝 | Krawczyk 비 | 상자 반경 | 사슬 폭 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **313** | Figure8 (312의 짝) | **CERTIFIED** | PASS | PASS | PASS | PASS | 312 | 16,580 | 7.5e−8 | 1e−35 | **1e−29** |
| **353** | Figure8 (352의 짝) | **CERTIFIED** | PASS | PASS | PASS | PASS | 330 | 17,622 | 3.7e−7 | 1e−35 | 1e−30 |
| 32 | Broucke (II.17.B) | FAILED | PASS | PASS | PASS | **FAIL** | 102 | 10,867 | 7.8e−3 | **1e−37** | **1e−29** |
| 17 | Intermediate_Moth (VIIa.11.A) | FAILED | PASS | PASS | PASS | **FAIL** | 70 | 9,244 | 1.1e−4 | **1e−37** | **1e−29** |

| row | s₁ | s₂ | α₁ | α₂ | ③ 최소 각 간격 | det D | 3차 jet 중앙 상대 반폭 |
|---|---|---|---|---|---|---|---|
| 313 | 1.4466782063 | 1.8991106626 | 0.1213031789 | 0.0507674725 | 0.019768 | [−140452259.07, −140448115.69] (폭 4,143, 상대 2.9e−5) | 1.9e−8 |
| 353 | 0.0976637847 | 1.7652132721 | 0.2422250709 | 0.0778932863 | **0.008545** | [−806286443.47, −805966959.56] (폭 319,484, 상대 4.0e−4) | 2.9e−8 |
| 32 | 1.2874127809 | 1.9556149852 | 0.1386979049 | 0.0335926897 | 0.033593 | ±1.97e+32 (대칭) | 2.2e+8 |
| 17 | −1.7293217450 | 1.9968980782 | 0.4162333440 | 0.0088652646 | **0.008865** | ±7.84e+33 (대칭) | 5.5e+7 |

(3차 jet 중앙 상대 반폭은 전달된 `jet{n}.json`의 3차 항목 34개에서 직접 잰 값입니다 — 1~6차의 80계수
판독값과 자릿수가 같지 않으므로 조건 (b)의 판정에는 쓰지 않고 참고로만 적습니다. 자세한 것은
`batch_results/STAGE4_INDEX.json`의 note.)

**사슬 폭 — 1e−30의 벽이 드러난 배치입니다.** 313은 6차와 같은 자리(링크 139, 1.043e−30)에서, 32는 링크 127
(1.0196e−30), 17은 링크 117(1.0134e−30)에서 거절됐습니다. 세 행을 `--width 1e-29`로 재계획한 결과
**스텝 엔트리가 하나도 바뀌지 않았습니다**(313: 16,580개 중 0개, 32: 10,867개 중 0개, 17: 9,244개 중 0개 상이).
즉 폭은 이 세 궤도에서 스텝 크기 결정에 관여하지 않았고(다른 항이 구속), ①은 **같은 사슬에 링크 허용치만
10배로 넓힌 것**입니다. 927(5차)·313·32·17 네 행의 인증서가 `chain_width` 1e−29를 기록하고, 나머지 27행은 1e−30입니다.

**재계획이 캐시를 무효화합니다.** `verify.py`는 캐시 헤더에 **계획 파일의 SHA-256**을 넣고 대조합니다.
재계획하면 계획 바이트가 달라져 기존 캐시가 `cache provenance`로 거절되므로, **재계획 뒤에는 그 행의
캐시를 다시 빌드해야 합니다**. 6차의 32는 계획(1e−30)으로 빌드까지 끝낸 상태였는데, 1e−29 재계획 뒤
헤더 불일치로 10,867스텝을 처음부터 다시 빌드했습니다(약 30분, 927에서 했던 것과 같은 처리).
사슬 허용치만 넓히고 산술은 그대로인데도 재빌드가 필요한 이유이고, **8차부터는 계획 단계에서
폭을 1e−29로 두고 시작하거나, 계획 시점에 사슬 최대 편차를 측정해 기록**하는 것이 옳습니다(§8).

**row 313 — 6차의 미완이 닫혔습니다.** 312교차·16,580스텝, det D = [−140,452,259.07, −140,448,115.69]
(폭 4,143, 상대 2.9e−5). 짝 312는 별도 행이고, 이 궤도의 스펙트럼 s = (1.4466782063, 1.8991106626)은
스크리닝 값과 10자리까지 일치합니다.

**row 353 — 후보 풀 1순위가 그대로 통했습니다.** 스펙트럼 여유 0.235(7차 후보 중 최대), r_min 0.46,
330교차·17,622스텝. det D 폭 319,484(상대 4.0e−4)로 이번 배치에서 가장 넓지만 부호는 확정입니다.
③의 최소 각 간격이 **0.0085**로 0.01보다 작아, 0.01 여유를 기준으로 보는 독자를 위해 따로 적습니다
(1행 0.0084, 34/35 0.0046, 36/37 0.0042, 40/41 0.0026, 212 0.0054, 546 0.0089, 926/927 0.0047과 같은 계열).

**row 32·17 — ①②③은 닫히고 ④만 남는, 예고된 실패 모드입니다.** 두 행 다 스펙트럼 여유는 충분하고
(32: 0.044, 17: 0.0031) ②③도 여유 있게 통과했지만, r_min 0.0032·0.0031의 조우 궤도라 3차 jet의
상대 반폭이 1e+7~1e+8로 무너져 det D 구간이 ±10³²~10³⁴로 대칭이 됩니다. **"궤도가 twist 0"이라는
뜻이 아니라 그 상자에서 부호를 정할 수 없다는 뜻**이며, 6차의 8·13·16과 같은 원인입니다.

**2018 표 2 대조 — 11행 중 10행 완료.** 7차의 α는 인쇄값과 다음처럼 맞습니다(나머지 한 행은 row 21).

| 2018 라벨 | ν₁ | ν₂ | row | 우리 α₁ | 우리 α₂ | 상대 편차 |
|---|---|---|---|---|---|---|
| II.17.B | 0.138698 | 0.0335924 | 32 | 0.138697904937 | 0.033592689671 | 1.4e−7, 5.3e−6 |
| VIIa.11.A | 0.416228 | 0.0088735 | 17 | 0.416233344049 | 0.008865264639 | 1.3e−5, 9.3e−4 |

**실행 사고·중단 (사실대로).** (가) 한 번의 시스템 재시작으로 313·32 빌드가 몇 분 중단됐고, 캐시가
1,000스텝 단위로 체크포인트되므로 재개 지점부터 이어 갔습니다(손실 없음). (나) 32의 상자는 1e−35에서
거절되어 사다리 두 번째 칸인 **1e−37**에서 통과했고(1e−35: 링크 1,668 편차 1.05e−29), 17도 1e−37입니다.
(다) ① 독립 검증의 235비트 사슬은 313·353에서 1e−29·1e−28·1e−27 모두 거절됐습니다(측정값 1.0206e−29 /
1.0046e−28 / 1.0587e−27). 1e−25에서야 사슬이 닫혔고 그 상태에서 Krawczyk가 거절됐습니다(§6.5).

**비용.** 54,313스텝(313 16,580 + 353 17,622 + 32 10,867 + 17 9,244)을 2레인으로 돌려
18:20~00:10, 약 5시간 50분(재계획 3회, 32 캐시 재빌드, 4단계·인증서, 독립 ④·① 포함)이었습니다.

**미실행.** row 21(2018 IVc.12.B)과 후보 풀의 나머지 행(352·350/351·401/402·405/406·300·511·71)은
시간 한도로 시작하지 않았습니다. 앞의 둘(21·352)은 계획 일부만 있는 상태가 아니라 **계획도 없는
미착수**이며, 판정이 아니라 "미실행"입니다.

---

### 5.8 8차 배치 결과 (2026-12-15 23:40 ~ 2026-12-16 05:10) — fast_engine 전환 + 후보 풀 10행 완주

**바뀐 것 두 가지.** (가) 이번 배치부터 `three-body-kam/fast_engine/` 엔진을 씁니다. `astra_delivery/HHT6`의
파이프라인을 복사해 공간 제트 재귀(`fixed`)와 시간 재귀(`Series`)를 python-flint가 쓰는 것과 **같은 FLINT 3.6.0
`arb`/`acb` C API**로 다시 구현한 것이고, 원본 엔진은 한 바이트도 바꾸지 않았습니다(`sha256sum -c SHA256SUMS`
70개 항목 전부 OK, 2026-12-16 04:29 재확인). `batch/`의 단계 드라이버도 무수정이며, `PYTHONPATH`의 `kam`
패키지만 바뀝니다(`batch_prove.py --engine fast`, 이번에 추가한 옵션). 동치 근거는 `fast_engine/BENCHMARK.md`에
있고 오늘 `tests/test_equiv.py`를 다시 돌려 C 코어 ↔ 파이썬 참조 구현 **불일치 0**(N=30/34/12, acb 포함)을
재확인했습니다. (나) 계획 단계부터 사슬 폭을 **1e−29**로 시작했습니다. 7차에서 row 32가 1e−29로 재계획되면서
계획 해시가 바뀌어 10,867스텝 캐시를 버린 일이 있었으므로, 이번에는 10행 전부 처음부터 1e−29입니다(행별
`chain_width` 1e−29, 재계획 0회).

**결과 — 풀 10행 전부 4/4 인증.**

| row | 영역 | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 스펙트럼 여유 | 최소 각 간극 | det D | 3차 jet 중앙 상대반폭 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 511 | Figure8 | 21,173 | 390 | 4.5e−08 | 3.0e−31 | 0.0254464819 | 1.7706500555 | 0.229 | 8.1e−03 | [−1.8176e7, −1.8132e7] | 3.6e−07 |
| 71 | Figure8 | 7,849 | 144 | 8.7e−09 | 9.9e−32 | 1.4891523447 | 1.9103351859 | 0.090 | 2.1e−02 | [−4.0759e6, −4.0759e6] | 3.9e−10 |
| 300 | Figure8 | 16,463 | 306 | 1.1e−07 | 7.2e−31 | 1.6489205850 | 1.9187674882 | 0.081 | 4.7e−03 | [−4.2629e7, −4.2624e7] | 6.2e−08 |
| 405 | Figure8 | 19,444 | 348 | 5.6e−08 | 2.7e−31 | 1.5700407746 | 1.8832800296 | 0.117 | 3.0e−03 | [−5.5501e8, −5.5466e8] | 2.5e−08 |
| 406 | Figure8 | 18,739 | 348 | 2.6e−07 | 8.3e−31 | 1.5700407746 | 1.8832800296 | 0.117 | 3.0e−03 | [−3.6553e8, −3.6543e8] | 3.5e−07 |
| 352 | Figure8 | 18,079 | 330 | 4.0e−08 | 2.6e−31 | 0.0976637847 | 1.7652132721 | 0.235 | 8.5e−03 | [−1.0371e9, −1.0368e9] | 3.0e−09 |
| 350 | Figure8 | 18,102 | 330 | 4.2e−08 | 2.8e−31 | 1.6884715795 | 1.9292467181 | 0.071 | 5.1e−03 | [+5.3573e7, +5.3648e7] | 5.9e−10 |
| 351 | Figure8 | 17,626 | 330 | 3.8e−07 | 6.8e−31 | 1.6884715795 | 1.9292467181 | 0.071 | 5.1e−03 | [+4.1164e7, +4.1324e7] | 6.6e−09 |
| 402 | Figure8 | 18,818 | 348 | 2.3e−07 | 7.8e−31 | −0.1810035779 | 1.9073752058 | 0.093 | 4.9e−02 | [−8.5722e11, −8.5692e11] | 1.1e−08 |
| 401 | Figure8 | 19,572 | 348 | 9.7e−08 | 2.3e−31 | −0.1810035779 | 1.9073752058 | 0.093 | 4.9e−02 | [−1.3418e12, −1.3415e12] | 5.4e−08 |

합계 **175,865스텝 · 교차 3,222회**입니다. Krawczyk 비율 8.7e−09~2.6e−07, 사슬 링크 편차는 모두 1e−29보다
두 자릿수 이상 작습니다. **350/351과 405/406은 det D가 양수**로, 두 쌍 모두 twist가 반대 방향으로 걸립니다
(같은 스펙트럼, 다른 단면). 351·350은 s₁·s₂·각 간극이 소수점 끝까지 같고 `T·|E|^{3/2}`도 1e−16까지
일치하는 축척 사본이며, 352↔353(7차)·71↔72(2차)도 같은 관계입니다. 따라서 10행 중 **새 궤도 계열은 5개**
(405/406, 350/351, 401/402, 511, 300)입니다.

**실행 비용·속도 (4 vCPU, 2레인).** 23:40~05:10 중 계획·빌드·검증·이벤트·정규형·인증서·독립 ④·①을 모두
포함해 약 5시간 30분이었습니다(중간에 05:10까지의 독립 ① 재계산 포함). fast_engine 실측: 계획
**0.0115 s/스텝**(row 511, 21,173스텝 242.58초 — 7차 원본 엔진의 row 1 계획 0.0199 s/스텝 대비 1.7배),
젯 캐시 빌드 **0.09~0.11 s/스텝·레인**(2워커, 두 레인 동시 가동), 검증 0.005 s/스텝. 7차와 같은 규모의 행을
같은 조건에서 비교하면 `fast_engine/BENCHMARK.md`의 단계별 A/B(전체 34.4초 vs 62.4초, 1.82배)와 같은
자릿수입니다.

**row 21 (2018 IVc.12.B) — 미완, 판정 아님.** 1순위였고 1e−29로 처음부터 다시 계획했지만 13,400스텝에서
**t = 1.64019232**(공표 주기 T = 54.86의 3%)에 멈췄습니다. 스텝 크기가 h ≈ 9e−11까지 붕괴한 상태이고,
남은 구간을 200스텝당 1.8e−8씩만 나아갑니다. 원인을 재보니 **사슬 폭 문제가 아니라 해석적 시간 꼬리
한계**입니다: 그 상태에서 `plan.py`의 스텝 탐색을 그대로 재현하면 h = 1e−9는 Rejected, h = 1e−10에서만
통과하며, **폭을 1e−35·1e−30·1e−29·1e−27·1e−25·1e−22·정확점(0)으로 바꿔도 결과가 완전히 같습니다**
(`work/diag21.py`). 즉 그 상태는 복소시간 특이점에서 3.3e−7 떨어진 깊은 근충돌이고(3차원 충돌 근사로
r_min ~ 5e−5), 고정 스텝 규칙 0.65e−34/top은 이 근충돌을 지나려면 h를 1e−10 수준으로 유지해야 합니다.
h 감소율로 외삽하면 이 한 번의 근충돌 통과에만 **약 2e4스텝**(현 속도로 20분 이상)이 더 들고, 이후 회복
구간까지 합치면 row 21 하나가 계획 3시간+·빌드 미상입니다. float 스크리닝의 closure도 1.58e−08로 후보
10행 중 최악(나머지 1e−10~1e−11)이었습니다. **정칙화·적응 스텝 또는 단면 변경이 필요**하며, 그때까지
row 21은 "미실행"이 아니라 **"고정 스텝 사슬로는 이 배치에서 완주 불가"로 측정된 행**입니다. 부분 계획은
`work/row021/plan21.part_1e-29_13400steps.json`(git 제외)에 그대로 남겼습니다.

**8차 독립 검증.** 새로 인증한 10행 전부에 대해 ⑴ 무수정 `astra_delivery/HHT6/verify_twist.py`(④)와
⑵ 기존 235비트 독립 검증기(`batch/independent_batch.py`, ①)를 돌렸습니다. **④는 10행 모두 32/32 PASS**
(각 행 det D 구간이 인증서와 겹침, row 352 −1036930801.26±1.28e5). **①은 10행 모두 거절**입니다 —
1e−29에서 235비트 사슬 자체가 16,500~21,200스텝 누적에서 1e−29를 넘고(측정값 링크·편차 그대로 기록),
편차보다 한 자리 위로 올려 사슬이 닫힌 허용치는 350·352 1e−26, 406·511 1e−25, 402·405 1e−24,
401 1e−23, 300 1e−27이며 그 상태에서 Krawczyk가 거절됐습니다(비율 5.3e+08~2.3e+11). 71은 전달된
1e−35 상자에서 이미 거절(172.1)이고, 351은 1e−26에서도 사슬이 닫히지 않아 그 위 허용치는 배치 시간
안에 시도하지 못했습니다(353과 같은 조건). **통과로 적지 않았습니다.** 상세는 §6.6과
`batch_results/INDEPENDENT_CHECK.json`.

**미실행 없음.** 7차에서 남긴 후보 풀 10행(511·300·405·406·401·402·350·351·352·71)을 전부 돌려 전부
인증했습니다. 이번 배치에서 계획했으나 완주하지 못한 것은 row 21 하나입니다.

### 5.9 9차 배치 결과 (2026-12-16 05:20~10:30) — 후보 재선정 + 10행 4/4 인증, 지명 후보 5행은 ④/①에서 정지

**왜 후보를 바꿨나 (측정 근거).** 8차 §8의 9차 권고는 `screening.json`에서 ρ ≥ 0.5·미인증·Duet/88 제외로
기계적으로 뽑은 것이라, 남은 후보 중 **회전수가 큰(= 2번째 쌍이 포물선에 가까운) 행**이 앞에 섰습니다. 이
목록의 첫 행 154를 4단계로 돌린 결과가 그 성질을 그대로 보여줬습니다: ①②③은 통과하고 ④만 실패했는데,
실패 모양이 jet 조건이 아니라 **공명 분모**였습니다(det D 구간이 ±4.22e13로 대칭, `uniform_cubic_radius 0.0`).
기존 68개 인증서를 같은 축으로 다시 세어 보니 ④가 닫힌 행은 전부 **스펙트럼 여유(s₂−2) ≥ 1.2e−3**이고,
④가 막힌 근포물선 행은 1e−6 이하입니다(예외는 row 1의 2.8e−3과 40/41의 2.7e−4뿐, §8). 그래서 154·155·335·334를
마저 판정한 뒤, 남은 시간은 **`s₂−2 ≥ 1e−3`·`2−|s₁| ≥ 1e−2`·비공명 ≥ 1e−4**로 다시 뽑은 풀(69행)의 저렴한
순서로 돌렸습니다. 지명 후보 13행 중 494·495·691·690·841·842·910·911 8행은 실행하지 않았고 사유는 아래에
수치로 적었습니다.

**결과 — 새 풀 10행 전부 4/4 인증.**

| row | 영역 | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 스펙트럼 여유 | 최소 각 간극 | det D | 3차 jet 중앙 상대반폭 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 68 | Figure8 | 7,625 | 144 | 9.8e−08 | 2.7e−31 | 1.9468497468 | 1.9889900763 | 0.0110 | 3.36e−03 | [+4.8725e5, +4.8726e5] | 3.0e−09 |
| 67 | Figure8 | 7,857 | 144 | 2.5e−08 | 1.0e−31 | 1.9468497468 | 1.9889900763 | 0.0110 | 3.36e−03 | [+6.6375e5, +6.6376e5] | 1.4e−10 |
| 125 | Figure8 | 10,988 | 204 | 1.9e−06 | 4.7e−31 | 1.9083422478 | 1.9988341533 | 0.00117 | 5.44e−03 | [−3.6748e7, −3.6745e7] | 9.1e−10 |
| 126 | Figure8 | 10,986 | 204 | 2.4e−07 | 4.7e−31 | 1.9083422478 | 1.9988341533 | 0.00117 | 5.44e−03 | [−3.6624e7, −3.6624e7] | 3.3e−09 |
| 124 | Figure8 | 11,064 | 204 | 1.5e−06 | 5.2e−31 | 1.9581707629 | 1.9965294371 | 0.00347 | 4.48e−03 | [−3.9414e11, −3.9381e11] | 1.4e−08 |
| 123 | Figure8 | 11,068 | 204 | 4.3e−06 | 5.0e−31 | 1.9581707629 | 1.9965294371 | 0.00347 | 4.48e−03 | [−3.9704e11, −3.9553e11] | 2.0e−09 |
| 200 | Figure8 | 13,017 | 246 | 4.1e−08 | 4.1e−31 | 1.9832635912 | 1.9938333393 | 0.00617 | 4.40e−03 | [−4.9604e8, −4.9603e8] | 1.0e−10 |
| 199 | Figure8 | 13,326 | 246 | 9.2e−08 | 1.8e−31 | 1.9832635912 | 1.9938333393 | 0.00617 | 4.40e−03 | [−6.2829e8, −6.2814e8] | 2.1e−09 |
| 194 | Figure8 | 13,262 | 246 | 4.8e−07 | 5.3e−31 | 1.0956339618 | 1.9683696707 | 0.0316 | 2.83e−02 | [−9.8921e7, −9.8916e7] | 1.6e−09 |
| 193 | Figure8 | 13,770 | 246 | 1.6e−08 | 1.9e−31 | 1.0956339618 | 1.9683696707 | 0.0316 | 2.83e−02 | [−1.5023e8, −1.5023e8] | 3.7e−09 |

합계 **112,963스텝 · 교차 2,088회**, Krawczyk 비율 1.6e−08~4.3e−06, 사슬 링크 편차는 모두 1e−29보다 두 자릿수
이상 작습니다. 행 쌍 중 **68/67은 det D가 양수**(twist가 반대 방향)이고 나머지 네 쌍은 음수입니다. 축척 사본
여부는 `T·|E|^{3/2}`로 확인했습니다(§4.1과 같은 방법): 67·68 = 221.69352647937(완전 일치), 123·124 =
314.0643604995, 125·126 = 314.0653900076, 193·194 = 378.7165770879, 199·200 = 378.7319959925 — 각 쌍이
1e−15~1e−13까지 일치하므로 10행 중 **새 궤도 계열은 5개**입니다.

**지명 후보 5행 — 실행한 그대로.**

| row | 스텝 | ① | ② | ③ | ④ | 측정된 원인 |
|---|---|---|---|---|---|---|
| 154 | 11,686 | PASS | PASS | PASS | FAIL | det D [−4.2219688e13, +4.2219684e13] (폭 8.4e13, 0을 걸침), `uniform_cubic_radius 0.0`, s₂−2 = 1.0e−8 |
| 155 | 11,680 | PASS | PASS | PASS | FAIL | det D [−2.6550e13, +2.6550e13], s₂−2 = −6.0e−10 |
| 335 | 17,038 | PASS | PASS | PASS | FAIL | det D [−4.9159e12, +4.9156e12], s₂−2 = 3.8e−7 |
| 334 | 17,057 | PASS | PASS | PASS | FAIL | det D [−1.2775e13, +1.2775e13], s₂−2 = −3.7e−7 |
| 153 | 11,556 | **FAIL** | — | — | — | 사슬은 닫힘(1e−28에서 편차 1.5e−30), Krawczyk defect 3.91e−3·K/r 9.85e+06(r=1e−35), 9.85e+08(1e−37), 9.85e+09(1e−34), 9.85e+05(1e−33) → 반경으로 회복되지 않음 |

**153의 재계획 기록.** 153은 1e−29 계획에서 사슬 링크 4,602의 편차가 1.00047e−29로 허용치 1e−29를 5e−5
비율로 넘어 ①이 거절됐습니다. 1e−28로 재계획한 뒤 **스텝 11,556개 중 0개가 이전 계획과 달랐고**(폭 항목만
변경, 7차 313·32·17과 같은 사실의 재확인), 그 계획으로 사슬은 닫혔지만 Krawczyk가 위 표의 비율로 거절했습니다.
이때 153의 캐시 530 MB는 계획 해시가 바뀌어 폐기하고 다시 빌드했습니다(재계획→재빌드의 비용 그대로).

**실행하지 않은 6행의 사유(스크리닝 수치).** 691(−2.0e−4)·690(−1.1e−4)·910(−2.4e−4)·911(−5.2e−5)·
841(−3.1e−5)·842(−2.2e−8)는 2번째 쌍의 `s₂−2`가 음수, 즉 float 단계에서 이미 쌍곡입니다(잔차 바닥 1e−8보다
2~4자릿수 큼). ②선형안정이 타원 조건을 만족하지 못하므로 4단계 인증서를 만들 수 없고, ④는 계산 대상이
아닙니다. 각 행 21,600~24,500스텝(4코어 17~19분)을 ② 거절 확인에만 쓰지 않기 위해 실행하지 않았고,
**판정하지 않은 행으로 남깁니다**(FAILED로 세지 않음). 494(9.6e−8)·495(1.6e−9)는 타원 여유는 있으나
④가 154·155와 같은 근포물선 모드로 막힐 것으로 예상되어 같은 이유로 미실행입니다.

**실행기·비용.** 9차는 4개의 단일 워커 레인(`work/drive9.py`, 큐·클레임·좀비 클레임 회수·검증 전용 창
보장)으로 돌렸습니다. 05:20~10:00에 15행(인증 10 + 지명 5) 181,980스텝을 처리했고, 09:28~10:30에 독립
④·①을 붙였습니다. 젯 빌드는 이번 세션에서 **레인당 4.2~4.7스텝/초(스텝당 0.21~0.24초, 단일 워커)** 로 측정됐고, 유휴
상태에서 `piece`를 직접 재도 0.175~0.181 s/스텝이었습니다. 8차의 기록은 "0.09~0.11 s/스텝·레인(워커 2)"
이므로 코어당 0.18~0.22초로 **같은 범위**입니다(계획 0.0115 s/스텝, 검증 0.005~0.014 s/스텝도 같습니다).
8차 §5.8의 "row 300 빌드 194초"는 **재개된 마지막 호출의 시간**이라 총 빌드 시간으로 읽으면 안 됩니다
(build.log에 `resume after`가 7회 있고, 1,000스텝에 89.7초 = 코어당 0.18초가 실제 속도입니다).
따라서 이번 배치의 스텝당 원가는 8차와 같고, 소요 시간 차이는 행 수·실패 재시도·독립 ①에 들어간 시간
때문입니다.

### 5.10 10차 배치 결과 (2026-12-16 10:38~14:56) — 권고 1순위 10행 중 8행 4/4, 151·359는 ④에서 정지

**무엇을 돌렸나.** 9차 §8이 권고한 목록(미인증·Duet/88 제외, `s₂−2 ≥ 1e−3`·`2−|s₁| ≥ 1e−2`·비공식 간격
≥ 1e−4로 기계적으로 거른 59행, float 스텝 × 2.75로 비용 순)의 앞 10행을 **사슬 폭 1e−29로 처음부터**
계획해 `fast_engine`으로 돌렸습니다. 4개 단일 워커 레인(`work/drive10.py`, 9차와 같은 큐·클레임·검증 전용
창)으로 10행 **177,505스텝**을 처리했습니다. 후보 목록의 나머지(426·483·482·321 등)는 세션 예산 안에
들이오지 않아 실행하지 않았고, **판정하지 않은 행**으로 남깁니다(§8).

**결과 — 8행 4/4 인증, 2행 ④ 정지.**

| row | 영역 | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 스펙트럼 여유 | 최소 각 간격 | det D | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 312 | Figure8 (313의 짝) | 17,058 | 312 | 3.68e−08 | 2.5e−31 | 1.4466782063 | 1.8991106626 | 0.1009 | 1.98e−02 | [−1.9016e8, −1.9014e8] | 3.4e−10 | **CERTIFIED** |
| 358 | Figure8 (359의 짝) | 17,810 | 330 | 2.61e−07 | 2.0e−31 | −0.7556826022 | 1.9963259328 | 0.00367 | 9.65e−03 | [−5.5665e8, −5.5481e8] | 7.8e−11 | **CERTIFIED** |
| 359 | Figure8 (358의 짝) | 17,457 | 330 | 4.91e−05 | 5.7e−31 | −0.7556826022 | 1.9963259328 | 0.00367 | 9.65e−03 | [−7.3811e9, +6.4777e9] | **3.55e−07** | ④ FAIL |
| 403 | Figure8 (404의 짝) | 19,494 | 348 | 2.10e−08 | 2.7e−31 | 1.8543176627 | 1.9629715802 | 0.0370 | 2.25e−04 | [−5.3389e9, −5.3383e9] | 2.8e−09 | **CERTIFIED** |
| 404 | Figure8 (403의 짝) | 18,770 | 348 | 2.08e−07 | 7.8e−31 | 1.8543176627 | 1.9629715802 | 0.0370 | 2.25e−04 | [−3.4958e9, −3.4956e9] | 1.2e−09 | **CERTIFIED** |
| 411 | Figure8 (412의 짝) | 18,796 | 348 | 9.82e−08 | 2.6e−31 | 0.8699720400 | 1.9630886224 | 0.0369 | 3.06e−02 | [−1.0173e7, −1.0133e7] | 1.6e−07 | **CERTIFIED** |
| 412 | Figure8 (411의 짝) | 18,329 | 348 | 2.88e−08 | 5.7e−31 | 0.8699720400 | 1.9630886224 | 0.0369 | 3.06e−02 | [−7.7390e6, −7.7371e6] | 1.5e−07 | **CERTIFIED** |
| 413 | Figure8 (414의 짝) | 18,670 | 348 | 1.26e−07 | 2.4e−31 | 1.9884821024 | 1.9968306390 | 0.00317 | 8.33e−04 | [−3.3452e9, −3.3396e9] | 7.4e−10 | **CERTIFIED** |
| 414 | Figure8 (413의 짝) | 18,317 | 348 | 1.37e−07 | 5.5e−31 | 1.9884821024 | 1.9968306390 | 0.00317 | 8.33e−04 | [−2.7329e9, −2.7302e9] | 1.6e−09 | **CERTIFIED** |
| 151 | Figure8 | 12,804 | 222 | 1.02e−02 | 1.0e−30 | 0.1825663512 | 1.9913182064 | 0.00868 | 1.48e−02 | ±5.80e15 | **1.60e−04** | ④ FAIL |

합계 **10행 177,505스텝 · 교차 3,282회, 그중 8행 인증(147,244스텝·교차 2,730회)**, Krawczyk 비율 2.1e−08~2.6e−07(인증 8행), 사슬 링크 편차는
모두 1e−29보다 두 자릿수 이상 작습니다. **312는 313의 축척 사본**(`T·|E|^{3/2}` 일치)이므로 새 궤도가 아니고,
새 궤도 계열은 **358/359 · 403/404 · 411/412 · 413/414 네 개**입니다. ④가 닫힌 8행의 det D는 모두 음수이고
(양수 twist는 이번 배치에 없습니다), 403/404와 413/414는 ③의 최소 각 간격이 2.25e−04·8.33e−04로 9차의
10행(3.4e−03~2.8e−02)보다 좁습니다 — 그래도 ③은 Arb 게이트를 통과했습니다.

**151 — 여유는 넓은데 jet이 넓다.** ①②③ 통과(교차 222, K/r 1.02e−02 — 이번 배치에서 가장 큰 비율이지만
1보다 두 자릿수 작음), ④ 실패. det D 구간이 ±5.80e15로 대칭이고 `uniform_cubic_radius 0.0`입니다. 스펙트럼
여유 8.68e−3는 인증 행들과 같은 자릿수인데, **3차 jet 중앙 상대 반폭이 1.60e−04**로 인증 행(1e−09~1e−07)보다
3~5자릿수 큽니다. r_min·|E| = 0.40으로 조우 궤도가 아니므로 원인은 (나) 큰 3차 반경 쪽입니다.

**359 — 358의 축척 사본인데 ④가 갈렸다.** 두 행은 s₁ = −0.7556826022, s₂ = 1.9963259328, ③ 최소 간격
9.65e−03이 10자리까지 같고 `T·|E|^{3/2}`도 일치합니다(같은 궤도의 다른 뉴턴 축척). 그런데 358의 3차 jet 중앙
상대 반폭은 7.8e−11, 359는 3.55e−07로 **4,500배** 차이가 나고, 그 결과 358의 det D는 [−5.5665e8, −5.5481e8]로
닫히는데 359는 [−7.3811e9, +6.4777e9]로 0을 걸칩니다. 즉 **④의 성패는 궤도의 성질만으로 정해지지 않고,
같은 궤도를 어느 스텝 사슬로 지나며 3차 jet을 얼마나 좁게 봉인했는가에 달려 있습니다.** 9차 §8이 "④ 통과의
실질 조건은 (a) 스펙트럼 여유와 (b) jet 조건의 곱"이라고 적은 것을 이번 배치가 짝 비교로 직접 보여 줍니다:
(여유)/(3차 jet 중앙 상대반폭)이 닫힌 행 2.0e6~3.0e8, 막힌 행 1.0e4(359)·54(151)로 갈렸습니다.

**실행기·비용.** 10차는 4개 단일 워커 레인으로 돌렸습니다(9차와 같은 구성). 10:38~14:56에 10행 177,505스텝을
처리했고, 그 사이 독립 ④(15:02~15:04)와 독립 ①(15:08~15:34)을 붙였습니다. 젯 빌드는 레인당
**3.3~4.0스텝/초(스텝당 0.25~0.30초, 단일 워커)** 로 측정됐습니다 — 9차의 4.2~4.7스텝/초보다 약 15% 느린데,
이번 배치의 행들이 더 길고(17~19k스텝) 캐시 재개 시 샤드 전체를 다시 읽는 비용(`built()` 검사)이 행마다
붙었기 때문입니다. 계획 0.0115 s/스텝, 검증 0.005~0.014 s/스텝은 8·9차와 같은 범위입니다. 회수한 디스크는
행별 젯 캐시 0.6~0.9 GB(인증 후 `batch_prove.py`가 자동 삭제, 실패 행은 jet이 남아 재빌드 가능)입니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
for L in a b c d; do BUDGET=240 LANE=$L QUEUE=151,312,359,358,412,411,414,413,404,403 \
  WORKERS=1 WIDTH=1e-29 ENGINE=fast python3 drive10.py; done     # 한 슬라이스(레인 병렬)
python3 status10.py 151,312,359,358,412,411,414,413,404,403      # 진행 한 줄씩
python3 report10.py 151,312,359,358,412,411,414,413,404,403      # 보고서용 수치 한 줄씩
```

---

### 5.11 11차 배치 결과 (2026-12-16 15:26~19:49) — 여유 우선 12행 중 8행 4/4, 4행은 ④에서 정지

**무엇을 돌렸나.** 10차 §8의 권고(미인증·Duet/88 제외, `2−|s₂| ≥ 1e−3`·`2−|s₁| ≥ 1e−2`·4차 비공명 간격
≥ 1e−4로 거른 뒤 스펙트럼 여유 ≥ 1e−2 중 float 스텝 × 2.75 비용 순) 앞 12행을 **사슬 폭 1e−29로 처음부터**
계획해 `fast_engine`으로 돌렸습니다. 4개 단일 워커 레인(`work/drive11.py`)으로 12행 **201,234스텝**을
15:26~19:49(4시간 23분)에 처리했습니다. 행 507은 21,911스텝으로 가장 길어 후반부에 2워커로 돌렸습니다.

**결과 — 8행 4/4 인증, 4행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | Figure8 (6의 사본) | 0.5423 | 2,247 | 42 | 2.46e−09 | 7.9e−32 | −0.2775772005 | 1.0870625332 | 0.913 | 2.50e−02 | [−6.219639e6, −6.219639e6] | 4.4e−09 | 1.5e−11 | **CERTIFIED** |
| 54 | Intermediate_Moth | 0.0102 | 11,153 | 128 | 5.13e−05 | 2.0e−30 | −0.3473626455 | 1.7847868393 | 0.215 | 5.43e−02 | ±5.4248e29 | — | 2.6e+04 | ④ FAIL |
| 91 | Intermediate_Moth | 0.0116 | 13,641 | 164 | 1.36e−05 | 2.1e−30 | −0.6922010484 | −0.2731404059 | 1.308 | 3.44e−02 | ±7.9495e25 | — | 7.5e+03 | ④ FAIL |
| 349 | Figure8 (348의 짝) | 0.5219 | 17,813 | 330 | 3.16e−07 | 8.5e−31 | −1.3351515606 | 1.0096758905 | 0.665 | 3.48e−02 | [−3.060423e10, −3.059176e10] | 4.1e−04 | 9.3e−07 | **CERTIFIED** |
| 348 | Figure8 (349의 짝) | 0.5219 | 18,491 | 330 | 1.50e−08 | 2.4e−31 | −1.3351515606 | 1.0096758905 | 0.665 | 3.48e−02 | [−4.628956e10, −4.628939e10] | 3.7e−06 | 6.4e−09 | **CERTIFIED** |
| 324 | Figure8 (323의 짝) | 0.4192 | 17,646 | 318 | 1.15e−06 | 1.3e−30 | −1.4367025666 | 1.4191564261 | 0.563 | 3.99e−03 | [−2.786233e8, −2.514292e8] | 0.103 | 2.4e−07 | **CERTIFIED** |
| 323 | Figure8 (324의 짝) | 0.4192 | 18,430 | 318 | 8.44e−07 | 3.2e−31 | −1.4367025666 | 1.4191564261 | 0.563 | 3.99e−03 | [−4.338516e9, +3.504103e9] | **18.8** | 1.6e−06 | ④ FAIL |
| 426 | Figure8 | 0.5369 | 19,371 | 354 | 9.42e−08 | 2.8e−31 | 0.2141945430 | 1.9753838021 | 0.0246 | 2.50e−02 | [−4.857840e7, −4.856814e7] | 2.1e−04 | 1.7e−07 | **CERTIFIED** |
| 321 | Figure8 | 0.4052 | 18,293 | 318 | 6.19e−04 | 1.4e−30 | −0.3624999610 | 1.6528264613 | 0.347 | 6.56e−03 | ±1.0419e15 | **2.5e+07** | 2.0e−04 | ④ FAIL |
| 510 | Figure8 (511의 사본) | 0.5583 | 21,225 | 390 | 1.46e−08 | 2.9e−31 | 0.0254464819 | 1.7706500555 | 0.229 | 8.10e−03 | [−1.853268e7, −1.852333e7] | 5.1e−04 | 1.1e−07 | **CERTIFIED** |
| 508 | Figure8 | 0.5304 | 21,013 | 390 | 2.04e−07 | 9.5e−31 | −0.9396274126 | 0.7547061955 | 1.060 | 1.65e−02 | [−1.412215e8, −1.411813e8] | 2.9e−04 | 1.0e−06 | **CERTIFIED** |
| 507 | Figure8 | 0.5217 | 21,911 | 390 | 1.55e−08 | 2.8e−31 | −1.7406309120 | 0.5959631287 | 0.259 | 1.44e−02 | [−8.28420e7, −8.28246e7] | 2.1e−04 | 1.5e−07 | **CERTIFIED** |

합계 **12행 201,234스텝 · 교차 3,472회, 그중 8행 인증(139,717스텝·교차 2,544회)**, 인증 8행의 Krawczyk 비율
1.5e−08~3.2e−07, 최대 사슬 링크 편차는 모두 1e−29보다 두 자릿수 이상 작습니다. 인증 8행의 det D는 모두
**음수**이고(양수 twist는 이번 배치에 없음), **7은 6의, 510은 511의 축척 사본**이므로 새 궤도 계열은
**348/349 · 324 · 426 · 507 · 508 다섯 개**입니다(323은 ⑤에서 멈춰 324의 짝이 새 궤도로 세어지지 않음).

**④의 예측 지표를 바꿔야 한다는 증거 세 가지.**

1. **스펙트럼 여유는 ④를 예측하지 못합니다.** 이번 배치에서 가장 작은 여유(0.0246)를 가진 **426이 인증**됐고,
   여유가 0.563으로 같은 **323과 324가 갈렸습니다**(324 인증·323 실패). 10차의 358/359와 같은 구조이지만,
   10차는 "여유가 작은 행이 막힌다"는 방향이었고 이번에는 **방향이 반대**입니다. 여유로 정렬한 큐 자체가
   ④를 위한 정렬이 아니었습니다.
2. **deg-3 jet 중앙 상대반폭도 단독으로는 부족합니다.** 인증 8행은 1.5e−11~1.0e−6, 실패 4행은 2.6e+04·7.5e+03·
   1.6e−6·2.0e−4입니다. 323(1.6e−6)은 인증된 508(1.0e−6)과 **같은 자릿수**이고, 321(2.0e−4)은 인증 행들의 위쪽
   끝과 겹칩니다. jet 폭만으로는 경계가 서지 않습니다.
3. **갈리는 값은 det D 구간의 상대 폭입니다.** 인증 8행 **4.4e−09 ~ 0.103**, 실패 4행 **18.8 · 2.5e+07 ·
   (0을 정확히 걸쳐 비율이 정의되지 않음) 54·91**. 두 무리가 최소 두 자릿수 벌어집니다. 이 값은 `finish`
   한 번(행당 0.17~0.27초)이면 나오므로, 다음 배치부터는 `verify` 직후 `finish`를 돌려 **상대 폭을 먼저
   기록**하고 1e−1을 넘는 행은 "④ 실패 예정"으로 로그에 남깁니다.

**54·91 — 저 ρ 행.** 둘 다 `Intermediate_Moth`이고 ρ가 0.0102·0.0117로 2차 스크리닝 문턱(ρ ≥ 0.01) 바로
위입니다. ④ 실패 원인은 jet 폭(2.6e+04·7.5e+03)인데, 이는 조우 때문이 아니라(두 행의 교차는 128·164로 이번
배치에서 가장 적음) **2차 회전수가 작아 3차 정규형 계수가 상대적으로 크게 흔들리는** 쪽으로 보입니다.
스펙트럼 여유가 0.215·1.308로 넉넉한데도 ④가 닫히지 않는 첫 사례이므로, ④ 사전 판정에는 ρ(또는 2차 twist
지표)를 함께 넣어야 합니다. 가설 단계이므로 문장으로만 남깁니다.

**실행기·비용.** 4개 단일 워커 레인으로 15:26~19:49에 12행 201,234스텝을 처리했습니다. 젯 빌드는 레인당
**3.3~5.0스텝/초(스텝당 0.20~0.30초, 단일 워커)** 로 10차와 같은 범위이고, 행이 21,911스텝까지 길어지면서
후반부에는 두 레인을 2워커로 돌려 처리량을 유지했습니다(507 구간 7.5~11.5스텝/초). 계획은 0.011~0.016 s/스텝
(행 510은 21,225스텝에 219초), 검증 98~117초/행, events 2.3~2.8초, finish 0.16~0.27초입니다. **11차에서
확인한 실행기 문제 2건**을 그대로 남깁니다:
(가) 레인 하나가 자기 행을 끝내고 큐의 나머지가 전부 다른 레인에 클레임되어 있으면 **그 레인이 즉시 종료**해
4 vCPU 중 하나가 유휴가 됩니다(11차 초반 실제로 발생). `drive11.py`에서 "미완료 행이 클레임 중이면 10초
대기 후 재시도"로 고쳐 이후 슬라이스에서 회수했습니다.
(나) 마지막 3행이 남았을 때는 큐 순서 때문에 가장 긴 507이 마지막에 시작되어 임계 경로가 됐습니다. 다음
배치는 **큐를 긴 행부터** 넣고, 후반에는 남은 행에 워커를 몰아주는 편이 좋습니다.
회수한 디스크는 인증 8행의 젯 캐시(행당 0.4~0.9 GB, `batch_prove.py`가 자동 삭제)입니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
for L in a b c d; do BUDGET=262 LANE=$L QUEUE=507,508,510,426,321,323,324,348,349,91,54,7 \
  WORKERS=1 WIDTH=1e-29 ENGINE=fast python3 drive11.py; done     # 한 슬라이스(레인 병렬)
sh run11.sh 262 507,508,510,426,321,323,324,348,349,91,54,7      # 위와 같되 진행 한 줄씩 출력
```

### 5.12 12차 배치 결과 (2026-12-16 21:16 ~ 2026-12-17 01:06) — 8행 중 5행 4/4, 3행은 ④에서 정지

**무엇을 돌렸나.** 11차 §8의 12차 1순위 목록(여유 ≥ 1e−2 중 `float 스텝 × 2.75` 비용 순, 10행)에서
**앞의 3쌍 6행(642/643 · 441/443 · 444/442)을 먼저 편성**하고, 레인이 비면서 **590/591을 추가**해 **8행 176,321스텝**을
사슬 폭 1e−29로 계획·처리했습니다(4개 단일 워커 레인, `work/drive12.py`; 꼬리 구간은 레인당 2워커).
**486·487은 착수하지 않았습니다** — 8행을 3시간 50분(767스텝/분, 11차와 같은 스텝당 원가)에 끝냈으니 10행
배치는 약 4시간 45분이고, 여기에 독립 ① 10행(약 1시간)과 문서·검증(약 50분)을 더하면 6시간을 넘습니다.
“한 세션에 완주·검증·푸시” 조건을 지키려고 8행에서 마감했습니다(§8).

**결과 — 5행 4/4 인증, 3행 ④ 정지(모두 det D가 0을 걸침).**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 441 | Figure8 (442) | 0.3808 | 21,029 | 360 | 2.37e−04 | 2.2e−30 | −1.7789790598 | 0.0034943738 | 0.221 | 1.11e−03 | [−3.6914e26, +3.6914e26] | **0 포함** | 2.2e−03 | ④ FAIL |
| 442 | Figure8 (441) | 0.3808 | 20,961 | 360 | 4.40e−05 | 2.3e−30 | −1.7789790598 | 0.0034943738 | 0.221 | 1.11e−03 | [−7.9542e17, +7.2002e17] | **0 포함** | 4.3e−05 | ④ FAIL |
| 443 | Figure8 (444) | 0.3836 | 21,012 | 360 | 1.31e−02 | 2.1e−30 | 0.0406159595 | 1.9688172662 | 0.0312 | 1.29e−02 | [−3.7802e22, +3.7802e22] | **0 포함** | 8.9e−03 | ④ FAIL |
| 444 | Figure8 (443) | 0.3836 | 20,959 | 360 | 4.53e−06 | 1.8e−30 | 0.0406159595 | 1.9688172662 | 0.0312 | 1.29e−02 | [−2.967583e11, −2.963881e11] | 1.25e−03 | 1.4e−05 | **CERTIFIED** |
| 590 | Figure8 (591) | 0.5219 | 22,756 | 414 | 3.56e−07 | 3.1e−31 | 1.7517122357 | 1.9781519444 | 0.0218 | 9.51e−03 | [4.4204e7, 4.4673e7] | 1.06e−02 | 2.1e−07 | **CERTIFIED** |
| 591 | Figure8 (590) | 0.5219 | 22,076 | 414 | 3.76e−06 | 8.3e−31 | 1.7517122357 | 1.9781519444 | 0.0218 | 9.51e−03 | [3.2298e7, 3.3781e7] | 4.49e−02 | 1.7e−07 | **CERTIFIED** |
| 642 | Figure8 (643) | 0.5230 | 24,214 | 432 | 2.62e−08 | 2.9e−31 | 0.4769075721 | 1.3831204796 | 0.617 | 4.52e−02 | [8.5147e9, 8.6039e9] | 1.04e−02 | 4.3e−09 | **CERTIFIED** |
| 643 | Figure8 (642) | 0.5230 | 23,314 | 432 | 2.34e−07 | 1.1e−30 | 0.4769075721 | 1.3831204796 | 0.617 | 4.52e−02 | [5.6007e9, 5.6040e9] | 5.97e−04 | 3.0e−07 | **CERTIFIED** |

합계 **8행 176,321스텝 · 교차 3,132회, 그중 5행 인증(113,319스텝·교차 2,052회)**, 인증 5행의 Krawczyk 비율
2.6e−08~4.5e−06, 최대 사슬 링크 편차는 모두 1e−30 이하입니다. 인증 5행 중 642·643·590·591의 det D는 **양수**, 444는 음수입니다
(441·442·443은 0을 걸쳐 부호 미정). 642/643과 590/591은 축척 사본 쌍이고, **444는 짝 443이 ④에서 멈춰 단독 궤도로
셉니다** — 새 궤도 계열은 **642/643 · 590/591 · 444 세 개**입니다.

**④ 사전 기록을 실행기에 붙였고, 8행 전부 예측이 맞았습니다.** 11차 §8.2의 권고대로 `verify`가
`jet{n}.json`을 쓰면 `events` **전에** `finish`(0.17~0.47초)를 먼저 돌려 det D 구간의 상대 폭
`(hi−lo)/|(hi+lo)/2|`을 `logs/finish.log`와 `work/rowNNN/detwidth.json`에 남기게 했습니다(`work/drive12.py`).
판정은 이렇게 갈렸습니다.

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 441 | 0 포함 → 실패 예정 | FAIL |
| 442 | 0 포함 → 실패 예정 | FAIL |
| 443 | 0 포함 → 실패 예정 | FAIL |
| 444 | 상대 폭 1.25e−03 → 통과 예상 | PASS |
| 590 | 1.06e−02 → 통과 예상 | PASS |
| 591 | 4.49e−02 → 통과 예상 | PASS |
| 642 | 1.04e−02 → 통과 예상 | PASS |
| 643 | 5.97e−04 → 통과 예상 | PASS |

즉 이번 배치는 **④를 맞힌 뒤에 기록한 것이 아니라, ④를 돌리기 전에 기록하고 맞혔습니다.** 문턱 1e−1은
인증 5행(최대 4.49e−02)과 실패 3행(모두 0 포함)을 그대로 갈랐습니다.

**여유(스펙트럼 여유)는 이번에도 ④를 예측하지 못했습니다.** 여유가 가장 큰 642/643(0.617)은 둘 다 인증,
여유 0.221의 441/442는 둘 다 정지, 여유 0.0312의 443/444는 **갈렸습니다**. 11차의 323/324(0.563에서 갈림),
10차의 358/359와 같은 구조이고, **축척 사본이 ④에서 갈리는 세 번째 사례**입니다 — 같은 궤도의 사본이라도
사슬 폭·스텝 수가 다르면 det D 외피의 폭이 10^9~10^15배 달라집니다(441 ±1e26 대 442 ±1e17,
443 ±1e22 대 444 ±1e11). “같은 궤도면 같은 판정”은 ④에 대해 성립하지 않는다는 §9의 문장이 3쌍 더 늘었습니다.

**3차 jet 중앙 상대반폭도 단독으로는 부족합니다**: 인증 444가 1.4e−05인데 실패 442가 4.3e−05로 **더 작고**,
실패 441(2.2e−03)은 인증 590(2.1e−07)과 5자릿수 벌어지지만 인증 443(8.9e−03)보다는 작습니다.

**실행기 변경 3건(모두 스케줄링·기록에만 관여, 산술 무관).**
1. **④ 사전 기록**: `verify` 직후 `finish`를 먼저 돌리고 det D 상대 폭을 남깁니다(위). `done()`도 정규형
   산출물 **그리고** `events{n}.json`이 모두 있어야 참이 되도록 바꿨습니다(11차 실행기는 `finish`만 끝나도
   행을 완료로 봤습니다).
2. **클레임 pid 재사용 버그(12차에서 실제로 발생)**: 세션이 끊긴 레인의 클레임은 pid가 같은 새 프로세스에
   재사용되면 “살아 있는 클레임”으로 보여 그 행이 **영원히 건너뛰어집니다**. 실제로 642·643이 6분간 두 레인에서
   빠졌습니다. 클레임에 `/proc/<pid>/stat`의 시작 시각(field 22)을 함께 적고 둘 다 맞아야 살아 있는 것으로
   보도록 고쳤습니다.
3. **캐시 줄 수 계산**: 샤드는 스텝 인덱스로 만들어져 마지막 샤드만 부분이므로, **마지막 샤드만 세도록** 바꿨습니다.
   이전에는 스테이지 결정마다 캐시 전체(행당 최대 1.1 GB)를 읽어 **슬라이스당 35~60초**를 잃었습니다(11차 §8.7이
   지목한 병목이 실측으로 확인됨). 고친 뒤 레인당 2.4→4.9~5.5스텝/초로 올라갔습니다.

**비용.** 8행 176,321스텝을 계획 포함 21:16~01:06(3시간 50분)에 처리했습니다. 젯 빌드는 레인당
**4.9~5.5스텝/초(2워커 꼬리 구간 11스텝/초)**, 계획은 0.010~0.011 s/스텝(642는 24,214스텝에 29초~245초,
재개 호출마다 나뉨), 검증 82~137초/행, events 2.0~2.4초, finish 0.17~0.47초입니다. 행당 젯 캐시는
0.9~1.1 GB였고 인증 5행은 `batch_prove.py`가 자동 삭제, ④ 정지 3행은 재검토용으로 남겼다가 배치 종료 시
삭제했습니다(jet·torsion은 남아 있어 재검증은 재빌드 없이 됩니다).

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
sh run12.sh 245 642,444 643,442 441,444 443,442   # 한 슬라이스(4레인, 레인별 큐)
sh run12b.sh 245 590 591                          # 꼬리: 행마다 2워커
python3 status12.py 642,643,441,443,444,442       # 스텝·캐시·jet·det D 한 줄씩
```

### 5.13 13차 배치 결과 (2026-12-17 06:31 ~ 10:38) — 8행 중 5행 4/4, 3행은 ④에서 정지(모두 det D가 0을 걸침)

**무엇을 돌렸나.** 12차 §8의 13차 1순위 목록(미인증·Duet/88 제외, `2−|s₂| ≥ 1e−3`·`2−|s₁| ≥ 1e−2`·4차
비공명 간격 ≥ 1e−4로 거른 뒤 스펙트럼 여유 ≥ 1e−2 중 float 스텝 × 2.75 비용 순)의 앞 **4쌍 8행
(486/487 · 728/729 · 544/545 · 688/689)** 을 사슬 폭 1e−29로 처음부터 계획해 `fast_engine`으로 돌렸습니다
(4개 단일 워커 레인 `work/drive13.py`, 꼬리 두 행은 레인당 2워커). 8행 **185,178스텝**을 06:31~10:38
(4시간 07분)에 처리했습니다. 9번째 후보 624(23,938스텝)는 더하면 20.9만 스텝이 되어 6시간 한도를 넘기므로
편성하지 않았습니다.

**결과 — 5행 4/4 인증, 3행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 486 | Figure8 (487) | 0.4627 | 21,089 | 378 | **7.85e−01** | 9.6e−30 | 1.4380270849 | 1.9804950607 | 0.0195 | 2.22e−02 | ±1.5929e46 | **0 포함** | 8.8e+01 | ④ FAIL |
| 487 | Figure8 (486) | 0.4627 | 21,014 | 378 | 1.35e−04 | 3.3e−30 | 1.4380270849 | 1.9804950607 | 0.0195 | 2.22e−02 | ±2.9692e17 | **0 포함** | 4.3e−01 | ④ FAIL |
| 544 | Figure8 (545) | 0.4194 | 22,921 | 402 | 7.16e−06 | 1.5e−30 | −0.4196074291 | 0.8430565062 | 1.157 | 3.17e−02 | ±2.5570e9 | **0 포함** | 8.4e−05 | ④ FAIL |
| 545 | Figure8 (544) | 0.4194 | 22,886 | 402 | 1.46e−06 | 1.7e−30 | −0.4196074291 | 0.8430565063 | 1.157 | 3.17e−02 | [−2.4791e9, −2.4670e9] | 4.91e−03 | 5.4e−05 | **CERTIFIED** |
| 688 | Figure8 (689) | 0.4700 | 24,776 | 444 | 1.21e−07 | 3.9e−31 | −0.9748742180 | 1.5560993240 | 0.4439 | 6.72e−03 | [−6.5688e9, −6.3615e9] | 3.21e−02 | 5.7e−07 | **CERTIFIED** |
| 689 | Figure8 (688) | 0.4700 | 23,869 | 444 | 3.97e−07 | 1.0e−30 | −0.9748742180 | 1.5560993240 | 0.4439 | 6.72e−03 | [−4.4650e9, −4.4597e9] | 1.18e−03 | 2.8e−08 | **CERTIFIED** |
| 728 | Figure8 (729) | 0.5314 | 24,312 | 456 | 3.08e−05 | 8.9e−31 | 1.6843602179 | 1.9219159302 | 0.0781 | 1.40e−03 | [−4.4183e14, −3.3643e14] | 0.271 | 1.3e−05 | **CERTIFIED** |
| 729 | Figure8 (728) | 0.5314 | 24,311 | 456 | 2.64e−05 | 8.9e−31 | 1.6843602179 | 1.9219159302 | 0.0781 | 1.40e−03 | [−4.4961e14, −3.2856e14] | 0.311 | 1.3e−05 | **CERTIFIED** |

합계 **8행 185,178스텝 · 교차 3,360회, 그중 5행 인증(120,154스텝·교차 2,202회)**, 인증 5행의 Krawczyk 비율
1.2e−07~3.1e−05, 최대 사슬 링크 편차는 모두 1e−30 이하입니다. 인증 5행의 det D는 모두 **음수**입니다.
새 궤도 계열은 **545(544는 ④ 정지로 단독) · 688/689 · 728/729 세 개**이고, 12차에 이어 **축척 사본 쌍이
둘 다 인증된 경우**가 이번에 두 번 나왔습니다(688/689, 728/729).

**④ 사전 기록은 이번에 처음 한 번 틀렸고, 그 한 번이 문턱의 위치를 알려 줍니다.**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 486 | 0 포함 → 실패 예정 | FAIL |
| 487 | 0 포함 → 실패 예정 | FAIL |
| 544 | 0 포함 → 실패 예정 | FAIL |
| 545 | 4.91e−03 → 통과 예상 | PASS |
| 688 | 3.21e−02 → 통과 예상 | PASS |
| 689 | 1.18e−03 → 통과 예상 | PASS |
| 728 | **0.271 → 실패 예정(>0.1)** | **PASS** |
| 729 | **0.311 → 실패 예정(>0.1)** | **PASS** |

8행 중 7행 적중입니다. 문턱 1e−1은 12차에서 8/8을 맞혔지만 이번에는 728·729를 실패로 예고했습니다.
지금까지의 관측을 모으면 **통과 4.4e−09 ~ 0.311**(324의 0.103, 728의 0.271, 729의 0.311), **실패 18.8 이상**
(323의 18.8, 321의 2.5e+07) 또는 **구간이 0을 걸침**(441·442·443·54·91·486·487·544)이므로, 1e−1은 **보수적
문턱**이고 실제 경계는 0.311과 18.8 사이에 있습니다. 다음 배치부터는 "1e−1 초과 = 실패 예정"이 아니라
**"0 포함 = 실패 예정, 그 외는 폭을 그대로 기록"**으로 적는 편이 정확합니다. 0을 걸치는 구간은 문턱과
무관하게 확실한 정지 신호입니다.

**486의 Krawczyk 비율 7.85e−01은 따로 적어 둡니다.** 인증 5행이 1.2e−07~3.1e−05인데 486은 0.785로
4~7자릿수 큽니다(487 1.35e−04, 544 7.16e−06). ①의 Krawczyk 게이트는 통과했지만(비율 < 1) 여유가 거의
없으므로, 이 행의 ①은 "아슬아슬한 통과"로 기록하고 재검토 대상에 남깁니다.

**여유와 jet 폭은 이번에도 ④를 예측하지 못했습니다.** 여유가 가장 작은 728/729(0.0781)가 둘 다 인증,
여유 1.157의 544/545가 갈렸고(544 정지·545 인증), 0.0195의 486/487은 둘 다 정지, 0.4439의 688/689는
둘 다 인증입니다. **축척 사본이 ④에서 갈리는 네 번째 사례**(358/359, 323/324, 443/444, 544/545)입니다.
3차 jet 중앙 상대반폭도 방향이 없습니다 — 인증 545가 5.4e−05인데 정지한 544가 8.4e−05로 더 크지도 않고,
정지한 487이 4.3e−01로 인증 728·729(1.3e−05)보다 4자릿수 큽니다.

**비용.** 8행 185,178스텝을 계획 포함 06:31~10:38(4시간 07분)에 처리해 **753스텝/분**으로 12차(767)·11차(765)와
같은 스텝당 원가였습니다. 젯 빌드는 레인당 4.2~5.2스텝/초(2워커 꼬리 구간 11스텝/초), 계획은 행당
133~170초(486·487은 여러 호출로 나뉨), 검증 101~191초/행, events 2.7~3.3초, finish 0.17~0.42초입니다.
행당 젯 캐시는 0.9~1.1 GB였고 인증 5행은 `batch_prove.py`가 자동 삭제, ④ 정지 3행은 jet·torsion을 남긴 채
캐시만 배치 종료 시 삭제했습니다.

**실행기 — 12차 개선점 셋은 그대로, 새 문제 하나(손실 3분).** 클레임의 pid+`/proc` 시작 시각 확인,
마지막 샤드만 세는 캐시 계산, `finish` 직후 det D 사전 기록이 모두 정상 동작했습니다. 새로 드러난 것은
`drive13.py`의 캐시 줄 수 계산이 "마지막 샤드를 뺀 모든 샤드 = 4,000줄"을 가정하는데, 빌드가 호출 경계에서
샤드를 476줄짜리로 하나 더 만든 경우(688의 `cache688.p6.jsonl`) 실제로 끝난 빌드를 한 번 더 돌린 것입니다.
`batch_prove.py`의 빌드 자체 완료 검사는 전체를 세므로 곧 "build ok"로 끝나 3분 손실에 그쳤고 판정에는
영향이 없습니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
sh run13.sh 250 688,728 689,729 544,487 545,486    # 한 슬라이스(4레인, 레인별 큐)
sh run13b.sh 250 728 729                           # 꼬리: 행마다 2워커
python3 status13.py 486,487,544,545,688,689,728,729
```

---

### 5.14 14차 배치 결과 (2026-12-17 11:29 ~ 16:00) — 8행 중 7행 4/4, 624는 ④에서 정지(det D가 0을 걸침)

**무엇을 돌렸나.** 13차 §8의 14차 1순위 8행 **624 · 811 · 808 · 804 · 803 · 685 · 684 · 687** 을 사슬 폭 1e−29로
처음부터 계획해 `fast_engine`으로 돌렸습니다(4개 단일 워커 레인 `work/drive14.py`, 레인별 큐
684→803 / 685→804 / 687→808 / 811→624). 8행 **203,233스텝**을 11:29~16:00(4시간 31분)에 처리했습니다
(**750스텝/분** — 13차 753·12차 767·11차 765와 같은 원가). 계획 스텝은 684 26,030 · 685 24,868 · 687 24,869 ·
803 26,711 · 804 25,619 · 808 25,778 · 811 25,534 · 624 23,824로 추정치 합(199,700)을 1.7% 웃돌았습니다.

**결과 — 7행 4/4 인증, 624 한 행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 624 | Figure8 | 0.4588 | 23,824 | 426 | 3.28e−03 | 1.8e−30 | 1.7459503738 | 1.9812286886 | 0.0188 | 1.56e−02 | ±1.0694e19 | **0 포함** | 2.9e−04 | ④ FAIL |
| 684 | Figure8 (685) | 0.3751 | 26,030 | 444 | 1.02e−06 | 5.5e−31 | −0.2124429604 | 1.0671041275 | 0.9329 | 3.88e−02 | [−6.3823e9, −6.1835e9] | 3.16e−02 | 1.3e−06 | **CERTIFIED** |
| 685 | Figure8 (684) | 0.3751 | 24,868 | 444 | 2.12e−06 | 1.7e−30 | −0.2124429604 | 1.0671041275 | 0.9329 | 3.88e−02 | [−4.0004e9, −3.8478e9] | 3.89e−02 | 1.9e−05 | **CERTIFIED** |
| 687 | Figure8 (686) | 0.3715 | 24,869 | 444 | 1.36e−06 | 1.6e−30 | −0.5902614440 | 0.8345954966 | 1.165 | 4.17e−02 | [−2.7791e10, −2.7782e10] | 3.52e−04 | 3.3e−06 | **CERTIFIED** |
| 803 | Figure8 | 0.5076 | 26,711 | 474 | 1.17e−07 | 3.2e−31 | −1.9329694643 | 1.9255265584 | 0.0670 | 4.49e−03 | [+5.6804e9, +5.9066e9] | 3.90e−02 | 8.9e−08 | **CERTIFIED** |
| 804 | Figure8 | 0.5153 | 25,619 | 474 | 7.29e−07 | 1.2e−30 | −1.6367171820 | 0.4294665993 | 0.3633 | 7.88e−03 | [+1.0975e7, +1.3254e7] | 0.188 | 1.1e−05 | **CERTIFIED** |
| 808 | Figure8 | 0.5408 | 25,778 | 474 | 3.50e−08 | 3.7e−31 | 0.2477356345 | 1.5669015415 | 0.4331 | 1.68e−02 | [−2.4101e8, −2.3899e8] | 8.39e−03 | 7.0e−08 | **CERTIFIED** |
| 811 | Figure8 | 0.5870 | 25,534 | 474 | 2.67e−07 | 3.7e−31 | 1.9063912870 | 1.9803030119 | 0.0197 | 4.18e−03 | [−1.5529e7, −1.5170e7] | 2.34e−02 | 1.3e−07 | **CERTIFIED** |

합계 **8행 203,233스텝 · 교차 3,654회, 그중 7행 인증(179,409스텝·교차 3,228회)**. 인증 7행의 Krawczyk 비율은
3.5e−08~2.1e−06, 최대 사슬 링크 편차는 모두 1e−30 이하입니다(624도 1.8e−30). 인증 7행의 det D 부호는
803·804가 **양수**, 나머지 다섯 행이 음수입니다. 새 궤도 계열은 **684/685 · 687 · 803 · 804 · 808 · 811 여섯 개**입니다 —
684/685는 축척 사본 쌍이 **둘 다** 인증됐고, 687은 686의 사본인데 686은 이번에 돌리지 않아 단독으로 세며
803·804·808·811은 단독 행입니다.

**④ 사전 기록 — 문턱을 뺀 첫 배치, 8/8 적중.**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 624 | **0 포함 → 실패 예정** | FAIL |
| 684 | 3.16e−02 → 기록 | PASS |
| 685 | 3.89e−02 → 기록 | PASS |
| 687 | 3.52e−04 → 기록 | PASS |
| 803 | 3.90e−02 → 기록 | PASS |
| 804 | 0.188 → 기록 | PASS |
| 808 | 8.39e−03 → 기록 | PASS |
| 811 | 2.34e−02 → 기록 | PASS |

13차 §8이 정한 대로 `finish` 직후(events 전) det D 상대 폭을 적되 **"0 포함 = 실패 예정, 그 외는 숫자만 기록"**
으로 했습니다. 624가 배치에서 유일한 0 포함 구간([−1.0694e19, +1.0694e19])이자 유일한 정지이고, 나머지 7행은
상대 폭 3.5e−4~0.188로 모두 인증됐습니다. 804의 0.188은 인증된 행 중 13차 729(0.311) 다음으로 넓은 값이고,
811의 0.0234도 13차 728·729(0.271·0.311)와 같은 띠입니다 — 13차까지의 관측(통과 4.4e−09~0.311, 실패는 18.8
이상 또는 0 포함)과 어긋나지 않으며, **문턱 없는 기록이 8/8을 맞혔으므로 이 규칙을 그대로 씁니다.**

**이번에는 3차 jet 열이 방향을 보였습니다.** 인증 7행의 3차 jet 중앙 상대반폭은 7.0e−08~1.9e−05인데 정지한
624는 2.9e−04로 한 자릿수 이상 큽니다. (스펙트럼 여유)/(3차 jet 중앙 상대반폭) 비는 624가 **65**, 인증 7행이
3.3e+04(804)·4.9e+04(685)·3.5e+05(687)·7.0e+05(684)·7.5e+05(803)·1.5e+05(811)·6.2e+06(808)입니다 — 10차가
관측한 경계(1e4과 2e5 사이)와 같은 자리입니다. 스펙트럼 여유 단독으로는 624(0.0188)와 811(0.0197)이 같은
띠인데 하나는 정지·하나는 인증이고, 804(0.363)와 808(0.433)은 넉넉합니다. 축척 사본 684/685는 둘 다
인증되어(13차 688/689·728/729에 이어 사본 쌍이 둘 다 닫힌 세 번째 사례) ④가 사본에서 갈리는 사례는 이번에
없었습니다.

**비용.** 8행 203,233스텝을 계획 포함 11:29~16:00(4시간 31분)에 처리해 **750스텝/분**으로 13차(753)·12차(767)·
11차(765)와 같은 스텝당 원가였습니다. 마지막 호출 기준 계획 19~77초, 검증 118~209초/행, finish 0.26~0.72초,
events 2.9~3.9초였고, 젯 빌드는 레인당 4.1~5.0스텝/초였습니다. 행당 젯 캐시는 0.9~1.1 GB였고 인증 7행은
`batch_prove.py`가 자동 삭제, ④ 정지 624는 jet·torsion을 남긴 채 캐시만 배치 종료 시 삭제했습니다.

**실행기 — 13차가 지적한 두 가지를 고쳐 `work/drive14.py`로 돌렸습니다.** (가) 13차 `drive13.py`의 클레임
생존 확인이 cmdline에서 `drive12.py`를 찾고 있던 복사 실수를 `drive14.py`로 바로잡았고, (나) 캐시 줄 수를
"마지막 샤드를 뺀 모든 샤드 = 4,000줄"로 가정하던 계산을 샤드별 실제 줄 수(파일 크기 키로 캐시, 마지막
샤드는 매번 계수)로 바꿔 13차 688에서 난 3분 재빌드를 없앴습니다. 둘 다 스케줄링·기록에만 관여하고
산술에는 관여하지 않습니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
sh run14.sh 265 684,803 685,804 687,808 811,624   # 한 슬라이스(4레인, 레인별 큐)
python3 status14.py 624,684,685,687,803,804,808,811
```

---

### 5.15 15차 배치 결과 (2026-12-17 17:00 ~ 22:10) — 7행 중 6행 4/4, 959는 ④에서 정지(0을 걸침), 723은 미실행

**무엇을 돌렸나.** 14차 §8의 15차 1순위 목록 **802 · 864 · 865 · 959 · 958 · 686 · 698 · 723** 중 일곱 행을
사슬 폭 1e−29로 계획해 `fast_engine`으로 돌렸습니다(4개 단일 워커 레인 `work/drive15.py`, 레인별 큐).
7행 **186,731스텝**을 17:00~22:10(5시간 10분)에 처리했고, **723은 계획(26,475스텝)까지만 하고 짓지 않았습니다** —
세션 예산과 6시간 한도를 맞추기 위해 끊었고 **판정하지 않은 행으로 남깁니다**(FAILED로 세지 않음).

**결과 — 6행 4/4 인증, 959 한 행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 802 | Figure8 | 0.5080 | 26,842 | 474 | 7.31e−08 | 3.0e−31 | −1.7622139606 | 1.9567440909 | 0.0433 | 3.32e−02 | [+6.3339e6, +6.4675e6] | 2.09e−02 | 1.5e−06 | **CERTIFIED** |
| 864 | Figure8 (865) | 0.5334 | 26,493 | 492 | 1.67e−06 | 1.1e−30 | −0.2768056223 | 1.9397329820 | 0.0603 | 3.92e−02 | [−1.7014e9, −1.6990e9] | 1.39e−03 | 2.2e−07 | **CERTIFIED** |
| 865 | Figure8 (864) | 0.5334 | 26,491 | 492 | 5.10e−07 | 1.2e−30 | −0.2768056223 | 1.9397329820 | 0.0603 | 3.92e−02 | [−1.6974e9, −1.6971e9] | 2.08e−04 | 3.6e−07 | **CERTIFIED** |
| 959 | Figure8 (958) | 0.5636 | 27,323 | 516 | 2.19e−06 | 9.2e−31 | −1.8955233413 | 1.9349853030 | 0.0650 | 2.20e−02 | [−2.825e8, +9.840e7] | **0 포함**(4.14) | 2.1e−06 | ④ FAIL |
| 958 | Figure8 (959) | 0.5636 | 27,897 | 516 | 1.03e−07 | 4.0e−31 | −1.8955233413 | 1.9349853030 | 0.0650 | 2.20e−02 | [−1.1467e8, −1.1320e8] | 1.29e−02 | 4.4e−08 | **CERTIFIED** |
| 686 | Figure8 (687) | 0.3715 | 26,034 | 444 | 2.08e−07 | 6.2e−31 | −0.5902614440 | 0.8345954966 | 1.165 | 4.17e−02 | [−4.4634e10, −4.4316e10] | 7.15e−03 | 9.0e−07 | **CERTIFIED** |
| 698 | Figure8 | 0.4128 | 25,651 | 450 | 4.47e−06 | 1.9e−30 | −1.8694019418 | 1.6910258692 | 0.1306 | 2.60e−02 | [−4.0457e10, −3.8740e10] | 4.34e−02 | 3.6e−05 | **CERTIFIED** |

합계 **7행 186,731스텝 · 교차 3,384회, 그중 6행 인증(159,408스텝·교차 2,868회)**. 인증 6행의 Krawczyk 비율은
1.0e−07~4.5e−06, 최대 사슬 링크 편차는 모두 1e−30 이하입니다. det D 부호는 802가 **양수**, 나머지 다섯 행이
음수입니다. 새 궤도 계열은 **802 · 864/865(쌍) · 958 · 698 넷**이고, 686은 14차 687의 축척 사본입니다.

**④ 사전 기록 — 문턱 없이 7/7 적중.**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 802 | 2.09e−02 → 기록 | PASS |
| 864 | 1.39e−03 → 기록 | PASS |
| 865 | 2.08e−04 → 기록 | PASS |
| 959 | **0 포함 → 실패 예정** | FAIL |
| 958 | 1.29e−02 → 기록 | PASS |
| 686 | 7.15e−03 → 기록 | PASS |
| 698 | 4.34e−02 → 기록 | PASS |

959의 det D는 [−2.825e8, +9.840e7]로 폭 3.81e8, 중점 −9.21e7 — **0을 안고 있고 상대 폭 4.14**입니다.
이로써 통과 범위는 4.4e−09~0.311, 정지 쪽은 4.14·18.8·2.5e7과 0 포함 대칭 구간으로 넓어졌습니다.
14차가 예고한 대로 **문턱 없는 기록이 7/7을 맞혔으므로 16차도 같은 규칙을 씁니다.**

**사본 쌍이 ④에서 갈리는 네 번째 사례 — 959(정지) 대 958(인증).** 두 행은 s₁·s₂·여유·각 간격·교차 수(516)가
같은 축척 사본인데, det D 외피가 ±10^8 규모에서 10^8배 다르게 갈렸습니다(959 [−2.825e8, +9.840e7] 대 958
[−1.147e8, −1.132e8]). 358/359·323/324·443/444에 이은 네 번째이고, "같은 궤도면 같은 판정"이 ④에서는
성립하지 않는다는 관측을 하나 더 보탭니다. 두 행의 3차 jet 중앙 상대반폭도 2.1e−06 대 4.4e−08로 두 자릿수
차이가 납니다.

**686 = 687의 사본, 14차 판정의 교차 확인.** s₁·s₂가 687과 16자리까지 같고(−0.5902614440 / 0.8345954966),
686은 det D [−4.4634e10, −4.4316e10]로 인증됐습니다. 687의 14차 값 [−2.7791e10, −2.7782e10]과 비교하면
중점이 1.6배, 상대 폭은 7.15e−03 대 3.52e−04로 20배 넓습니다 — **부호·판정은 같고 폭은 사본마다 다릅니다**
(사본이 ④에서 갈리지 않은 경우에도 외피는 같지 않다는 실측).

**698의 3차 jet 열.** 698은 3차 jet 중앙 상대반폭 3.6e−05로 이번 배치에서 가장 크지만(다른 5행 4.4e−08~1.5e−06)
det D 상대 폭 4.34e−02로 인증됐습니다. 14차의 (여유)/(jet) 비로 보면 698은 3.6e+03, 802는 2.9e+04,
864는 2.8e+05, 865는 1.7e+05, 958는 1.5e+06, 686은 1.3e+06으로, 10차가 관측한 경계(1e4과 2e5 사이)의
아래쪽에 698이 걸립니다 — **이 비는 경계 근처에서 방향만 주고 판정은 det D가 합니다.**

**비용과 오늘의 특이점 — 처리량이 세션 안에서 3배 넘게 변했습니다.** 17:00~19:50의 4레인 합계는
**400~680스텝/분**(14차는 750)이었는데, 20:25부터 한 레인에 워커 4개를 몰아 주니 **1,540스텝/분**, 이후
2레인×2워커로 **1,300~1,500스텝/분**이 나왔습니다. 같은 4 vCPU에서 같은 산술을 돌렸으므로 이는 엔진이 아니라
**머신 부하의 변화**로 보이며(그 시간대 load average가 3.4에서 1.5로 내려갔습니다), 원인을 확정하지는
못했습니다. 이 때문에 8행을 다 돌리지 못하고 7행에서 끊었습니다 — 계획 스텝은 802 26,842 · 864 26,493 ·
865 26,491 · 959 27,323 · 958 27,897 · 686 26,034 · 698 25,651(합 186,731, 추정 207,000보다 9.8% 적음)입니다.

**① 이 밀린 시간을 되찾은 방식.** 19:50 이후 세션은 "4레인 1워커"보다 **한 행에 워커를 몰아주는 편이
훨씬 빠르다**는 것을 실측했고(958: 1,543스텝/분), 꼬리 행 686·698은 2레인×2워커로 돌렸습니다. 이는 산술에
관여하지 않는 스케줄링 선택입니다.

**실행기.** `work/drive15.py`는 `drive14.py`의 사본이고 클레임 문자열만 `drive15.py`로 바꿨습니다. 추가로
꼬리용 러너 `run15d.sh`(1레인·4워커)와 `run15e.sh`/`run15f.sh`(3·2레인 + 독립 ① 동시 실행),
독립 ① 슬라이스 러너 `indep15.py`(행별 `--budget`·1,000스텝 체크포인트 재개)를 새로 만들었습니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
sh run15.sh 240 802,864,865,959,958,686,698 802,864,865,959,958,686,698 \
           802,864,865,959,958,686,698 802,864,865,959,958,686,698   # 4레인 슬라이스
sh run15f.sh 235 686 698                                          # 꼬리: 2레인 × 2워커
python3 indep15.py 235 4 802,864,865,958,686,698                  # 독립 ① (행별 재개)
python3 twist15.py 802,864,865,958,686,698                        # 독립 ④
```

---

### 5.16 16차 배치 결과 (2026-12-17 22:11 ~ 2026-12-18 03:30) — 8행 전부 판정, 7행 4/4, 236은 ④에서 정지

**무엇을 돌렸나.** 15차 §8의 16차 1순위 목록 **723 · 724 · 955 · 862 · 863 · 908 · 909 · 236** 여덟 행을 사슬 폭
1e−29로 계획해(723은 15차 계획 재사용, 나머지 7행은 새로 계획) `fast_engine`으로 돌렸습니다. 15차 후반의
실측을 따라 **한 행에 워커 4개**를 몰아 순차로 처리했습니다(`batch_results/work/drive16.py`·`run16.sh`, 1레인).
8행 **213,485스텝**을 22:11~03:30(5시간 19분)에 처리했고, **8행을 모두 판정**했습니다 — 미판정 행이 없습니다.

**결과 — 7행 4/4 인증, 236 한 행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 723 | Figure8 (724) | 0.4065 | 26,475 | 456 | 3.15e−07 | 5.6e−31 | −1.2037042996 | 1.6672296553 | 0.3328 | 3.48e−02 | [−1.3188e10, −1.3129e10] | 4.53e−03 | 2.9e−07 | **CERTIFIED** |
| 724 | Figure8 (723) | 0.4066 | 26,473 | 456 | 9.87e−07 | 4.9e−31 | −1.2037042996 | 1.6672296553 | 0.3328 | 3.48e−02 | [−1.4432e10, −1.1882e10] | 1.94e−01 | 9.0e−07 | **CERTIFIED** |
| 955 | Figure8 (954) | 0.5176 | 27,455 | 516 | 4.12e−07 | 1.1e−30 | −0.9649675659 | 0.2765075252 | 1.035 | 9.60e−03 | [−1.4130e8, −1.3962e8] | 1.20e−02 | 3.2e−05 | **CERTIFIED** |
| 862 | Figure8 (863) | 0.5168 | 27,677 | 492 | 3.19e−08 | 3.4e−31 | 0.9114470256 | 1.8049773774 | 0.195 | 3.30e−02 | [−1.2205e9, −1.2168e9] | 3.05e−03 | 1.0e−07 | **CERTIFIED** |
| 863 | Figure8 (862) | 0.5168 | 27,675 | 492 | 3.33e−08 | 3.3e−31 | 0.9114470256 | 1.8049773774 | 0.195 | 3.30e−02 | [−1.2220e9, −1.2133e9] | 7.15e−03 | 3.8e−08 | **CERTIFIED** |
| 908 | Figure8 (909) | 0.5063 | 26,953 | 504 | 4.50e−07 | 1.1e−30 | 0.1797901569 | 1.8822417542 | 0.1178 | 5.49e−02 | **[+3.5011e8, +3.5793e8]** | 2.21e−02 | 3.0e−07 | **CERTIFIED** |
| 909 | Figure8 (908) | 0.5063 | 26,960 | 504 | 4.90e−07 | 1.1e−30 | 0.1797901569 | 1.8822417542 | 0.1178 | 5.49e−02 | **[+3.4976e8, +3.6087e8]** | 3.13e−02 | 3.0e−06 | **CERTIFIED** |
| 236 | Intermediate_Moth (235) | 0.0263 | 23,817 | 272 | 1.07e−06 | 4.8e−31 | −1.9728886877 | 1.7218030833 | 0.0271 | 3.25e−02 | [−9.925e18, +9.925e18] | **0 포함**(4.4e+06) | 4.8e−01 | ④ FAIL |

합계 **8행 213,485스텝 · 교차 3,692회, 그중 7행 인증(189,668스텝·교차 3,420회)**. 인증 7행의 Krawczyk 비율은
3.2e−08~1.07e−06, 최대 사슬 링크 편차는 모두 1.1e−30 이하입니다. 새 궤도 계열은 **723/724(쌍) · 955 ·
862/863(쌍) · 908/909(쌍)** 넷이고, 236은 짝 235와 함께 Intermediate_Moth·근포물선 조우 계열입니다.

**④ 사전 기록 — 문턱 없이 8/8 적중.**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 723 | 4.53e−03 → 기록 | PASS |
| 724 | 1.94e−01 → 기록 | PASS |
| 955 | 1.20e−02 → 기록 | PASS |
| 862 | 3.05e−03 → 기록 | PASS |
| 863 | 7.15e−03 → 기록 | PASS |
| 908 | 2.21e−02 → 기록 | PASS |
| 909 | 3.13e−02 → 기록 | PASS |
| 236 | **0 포함 → 실패 예정** | FAIL |

통과 상한은 15차의 0.311(729)이고, 이번 배치의 최대 통과 값은 724의 0.194입니다. 236의 det D는
[−9.925e18, +9.925e18]로 폭 1.985e19, 중점 −4.5e12 — 0을 안고 있고 상대 폭 4.4e+06입니다. 15차의 959(4.14)와
624·443·441 등과 같은 "0을 안는 대칭 구간" 정지이고, 조우 궤도에서 3차 jet 중앙 상대 반폭이 4.8e−01까지
벌어진 §4.2의 (가) 모드입니다 — **궤도의 불안정 진술이 아니라 twist 부호를 확정하지 못했다는 기록**입니다.

**사본 쌍 세 쌍이 모두 함께 인증 — 판정은 같고 외피는 같지 않다.** 723/724는 s₁·s₂가 16자리까지 같고
(−1.2037042996 / 1.6672296553) det D 중점도 둘 다 −1.316e10인데, 외피 폭은 4.53e−03 대 1.94e−01로 **43배**
벌어졌습니다. 862/863은 3.05e−03 대 7.15e−03(**2.3배**), 908/909는 2.21e−02 대 3.13e−02(**1.4배**)입니다.
15차의 686/687(7.15e−03 대 3.52e−04, 20배)과 같은 관측이며, **④는 같은 궤도의 사본이라도 외피가 같지 않다**는
쪽을 세 쌍 더 보탭니다. 862와 863의 독립 ① 거절 지점도 8,349 대 8,347스텝으로 2스텝 차이였습니다.

**908/909 — 이 배치의 유이한 양수 det D.** det D가 [+3.5011e8, +3.5793e8]·[+3.4976e8, +3.6087e8]로 둘 다
양수입니다. 누적 인증 97행 중 det D가 양수인 행은 212·240·802 등 소수이고, 사본 쌍이 **둘 다** 양수로
닫힌 것은 처음 관측한 조합입니다.

**비용과 처리량.** 계획 8행(계획 217,485스텝, 인증서 기준 213,485스텝)과 빌드·검증을 5시간 19분에 끝냈고,
처리량은 **680~1,320스텝/분**을 오갔습니다. 같은 시각 `load average`가 3.0~9.3이었고 우리 프로세스는 항상
네 개였으므로, 변동은 엔진이 아니라 **호스트(공유 커널)의 이웃 부하**로 보입니다 — 15차 §5.15가 "원인 미확정"으로
남긴 그 변동입니다(**측정은 했지만 인과는 확정하지 않았습니다**). 워커를 6으로 올린 한 구간은 752스텝/분으로
4워커(900)보다 낮았습니다.

**실행기.** `work/drive16.py`는 `drive15.py`의 사본이고 실행 이름·로그 이름만 바꿨습니다. 새로 만든 것은
`work/run16.sh`(스트레이 킬·클레임 초기화 후 1레인 실행), `work/status16.py`, `work/indep16.py`(행별 `--budget`
슬라이스), `work/twist16.py`, `work/stage1_record16.py`, `work/stage4_add_batch16.py`, `work/summary16.py`,
`work/gather16.py`, `work/doc16.py`입니다. `batch/` 드라이버와 `batch_prove.py`의 산술 경로는 그대로이고
`producer_engine: "fast"`·사슬 폭 1e−29입니다.

**중간 산출물 주의.** 단계별로 `batch_prove.py`를 부르면 매 호출이 인증서를 다시 쓰므로, 계획·빌드만 끝난
행에는 `verdict: FAILED / failed_stage: 1_existence`(사유 "no jet file") **스텁 인증서**가 남습니다. 16차는
계획 직후 724·955·862·863·908·909의 스텁을 지웠고, 최종 집계는 jet·torsion·events까지 있는 인증서만
판정으로 셉니다(15차의 723 스텁과 같은 처리).

**재현 명령.**

```bash
cd three-body-kam
for n in 724 955 862 863 908 909 236; do
  python3 batch_prove.py $n --stage plan --workers 4 --limit 250 --width 1e-29 --engine fast
done
cd batch_results/work
sh run16.sh 270 723,724,955,862,863,908,909,236 4        # 1레인 × 4워커, 반복 호출로 이어서
python3 twist16.py 723,724,955,862,863,908,909           # 독립 ④
python3 indep16.py 265 4 723,724,955,862,863,908,909     # 독립 ① (행별 재개)
```

### 5.17 17차 배치 결과 (2026-12-18 03:29 ~ 09:07) — 8행 전부 판정, 954만 4/4, 7행은 ④에서 정지

**무엇을 돌렸나.** 16차 §8의 17차 목록 **954 · 879 · 664 · 665**(1순위)와 **283 · 904 · 905 · 856**(2순위)
여덟 행을 사슬 폭 1e−29로 새로 계획해 `fast_engine`으로 돌렸습니다. 16차와 같이 **한 행에 워커 4개**를 몰아
순차 처리했습니다(`batch_results/work/drive17.py`·`run17.sh`, 1레인). 8행 **265,454스텝**을
03:29~08:57(5시간 28분, 계획·검증 포함)에 처리했고 **미판정 행은 없습니다.**

**결과 — 954 한 행 4/4 인증, 7행 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 954 | Figure8 (955) | 0.5176 | 28,303 | 516 | 4.53e−08 | 4.3e−31 | −0.9649675659 | 0.2765075252 | 1.035 | 9.60e−03 | [−1.9481e8, −1.9443e8] | 1.95e−03 | 3.9e−08 | **CERTIFIED** |
| 879 | Figure8 | 0.3851 | 29,145 | 498 | 4.87e−05 | 2.1e−30 | 0.3130115225 | 1.3685449111 | 0.6315 | 3.51e−02 | [−3.7101e16, +3.7101e16] | **0 포함** | 8.2e−03 | ④ FAIL |
| 664 | Figure8 (665) | 0.3843 | 25,513 | 438 | 7.25e−06 | 2.1e−30 | −1.4739512550 | 0.5521828649 | 0.5260 | 1.69e−03 | [−2.4230e11, +2.2568e11] | **0 포함** | 2.3e−03 | ④ FAIL |
| 665 | Figure8 (664) | 0.3843 | 25,515 | 438 | 1.30e−05 | 2.1e−30 | −1.4739512550 | 0.5521828649 | 0.5260 | 1.69e−03 | [−2.7589e11, +2.5926e11] | **0 포함** | 4.4e−03 | ④ FAIL |
| 283 | Intermediate_Moth | 0.0321 | 26,340 | 304 | 9.19e−07 | 5.3e−31 | 0.8318630092 | 1.5128908902 | 0.4871 | 4.52e−02 | [−6.4928e14, +6.4928e14] | **0 포함** | 1.1e+01 | ④ FAIL |
| 904 | Intermediate_Moth (905) | 0.0237 | 44,965 | 512 | 1.62e−06 | 1.4e−30 | 0.2316344116 | 1.7087089190 | 0.2913 | 2.94e−02 | [−8.2569e19, +8.2569e19] | **0 포함** | 1.1e+02 | ④ FAIL |
| 905 | Intermediate_Moth (904) | 0.0237 | 44,721 | 512 | 8.70e−06 | 1.5e−30 | 0.2316344116 | 1.7087089190 | 0.2913 | 2.94e−02 | [−3.1661e22, +3.1661e22] | **0 포함** | 1.1e+03 | ④ FAIL |
| 856 | Intermediate_Moth | 0.0110 | 40,952 | 492 | 2.91e−05 | 7.8e−30 | 0.6132552773 | 0.6648765560 | 1.335 | 4.34e−03 | [−6.0758e31, +6.0758e31] | **0 포함** | 4.4e+05 | ④ FAIL |

합계 **8행 265,454스텝 · 교차 3,710회, 그중 인증 1행(28,303스텝·교차 516회)**. 인증 954의 Krawczyk 비율은
4.53e−08로 16차 인증 7행(3.2e−08~1.07e−06)의 가장 좋은 쪽이고, 최대 사슬 링크 편차는 7.8e−30 이하입니다.
영역은 Figure8 넷(954, 879, 664, 665)과 Intermediate_Moth 넷(283, 904, 905, 856)입니다.

**④ 사전 기록 — 문턱 없이 8/8 적중(누적 31/31).**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 954 | 상대 폭 1.95e−03 → 기록 | PASS |
| 879 | **0 포함 → 실패 예정** | FAIL |
| 664 | **0 포함 → 실패 예정** | FAIL |
| 665 | **0 포함 → 실패 예정** | FAIL |
| 283 | **0 포함 → 실패 예정** | FAIL |
| 904 | **0 포함 → 실패 예정** | FAIL |
| 905 | **0 포함 → 실패 예정** | FAIL |
| 856 | **0 포함 → 실패 예정** | FAIL |

통과 상한은 15차 729의 0.311 그대로입니다. 인증 954의 상대 폭 1.95e−03은 인증 행들의 4.4e−09~0.311 범위
안이고, 정지 7행은 예외 없이 0을 안는 대칭 외피입니다(±2.6e11 ~ ±6.1e31).

**후보 순위표가 ④를 예측하지 못했다는 것이 이 배치의 관측입니다.** 16차 §8은 여유·4차 비공명 간격·2차
나눗셈·Krein 간격으로 줄을 세워 954·879·664/665를 1순위로 올렸고, 그중 954만 닫혔습니다. 여유는
879 0.631 · 664/665 0.526 · 954 1.035로 셋 다 14~16차의 인증 행 범위(862 0.195, 908 0.118, 729 0.311의
통과 상한) 안이고, ③ 최소 각 간격도 1.69e−02~3.51e−02로 통과 행들과 같은 자릿수입니다. 즉 **④의 성패는
스크리닝 단계의 어떤 값으로도 갈리지 않았고**, 실제로 갈린 것은 `finish` 뒤에야 알 수 있는 3차 jet 봉인
폭과 det D 외피였습니다.

**사본 쌍 두 쌍이 모두 정지 — 사본의 ④는 "같은 판정, 다른 외피"의 반대쪽 확인입니다.** 954는 16차 955의
축척 사본으로 s₁·s₂가 10자리까지 같고 판정도 같으며(둘 다 인증), det D 외피는 955의 [−1.4130e8, −1.3962e8]
(상대 폭 1.20e−02) 대 [−1.9481e8, −1.9443e8](1.95e−03)로 6.1배 좁습니다. 664/665는 같은 궤도인데 **둘 다**
정지했고 외피는 [−2.4230e11, +2.2568e11] 대 [−2.7589e11, +2.5926e11]로 폭이 5.4e11 대 5.4e11으로 거의
같습니다. 904/905도 둘 다 정지했고 외피 폭은 1.65e20 대 6.33e22로 383배 벌어졌습니다 — 12차 443/444
(det D 외피 10^11배 차이) 이래 **사본이 ④에서 갈린 사례(323/324, 443/444, 958/959)와 함께 두 방향이 모두
관측**된 셈입니다.

**Intermediate_Moth 네 행은 조우 모드의 폭을 넓혔습니다.** 236(16차, jet 4.8e−01, ±9.93e18)이 세운 기록을
856이 jet 4.4e+05 · ±6.08e31로, 905가 ±3.17e22로 넘었습니다. 283은 이 계열에서 가장 좋은 조건(여유 0.487,
③ 간격 4.52e−02, jet 1.1e+01)인데도 ④가 닫히지 않아, ρ ≤ 0.032의 조우 궤도는 여유와 무관하게 det D가
0을 안는다는 관측을 네 행 더 보탭니다.

**비용과 처리량.** 계획 8행 265,454스텝(03:29~06:04, 1순위 계획은 954를 단독으로 돌린 뒤 879·664·665를
병렬로 계획)과 빌드·검증을 포함해 5시간 28분에 끝냈습니다. 빌드 처리량은 **약 900~1,500스텝/분**이었고
(1순위 108,476스텝 114분 = 약 950스텝/분, 2순위 156,978스텝 173분 = 약 907스텝/분), 같은 시각 호스트
`load average`는 1.0~3.0이었습니다. 15차 §5.15의 처리량 변동은 이번에도 재현됐지만 원인은 여전히
**미확정**입니다.

**실행기.** `work/drive17.py`는 `drive16.py`의 사본이고 실행 이름·로그 이름만 바꿨습니다. 새로 만든 것은
`work/run17.sh`(스트레이 킬·클레임 초기화 후 1레인 실행), `status17.py`, `indep17.py`, `twist17.py`,
`stage1_record17.py`, `stage4_add_batch17.py`, `summary17.py`, `gather17.py`, `doc17.py`입니다.
**산술에 관여하지 않는 변경 1건**이 있습니다: `batch/plan.py`의 체크포인트를 `plan{n}.part.json.tmp`에
쓰고 `os.replace`로 옮기도록 바꿨습니다. 904의 계획이 호출 종료 SIGKILL을 세 번 쓰기 도중에 맞아
체크포인트가 잘렸고(그때마다 0스텝부터 재시작해 20,000~23,000스텝 구간을 네 번 반복), 진행이 사실상
멈췄기 때문입니다. 바꾼 뒤 같은 호출에서 23,200→42,200스텝을 한 번에 전진했습니다. 사슬 산술, 스텝 탐색,
산출 `plan{n}.json` 형식은 그대로이고 `batch_prove.py`의 산술 경로도 그대로입니다.

**중간 산출물 주의.** 계획·빌드만 끝난 행에는 `verdict: FAILED / failed_stage: 1_existence`(사유 "no jet file")
**스텁 인증서**가 남습니다. 17차는 계획 직후 954·879·664·665·283·904·905·856의 스텁을 지웠고, 최종 집계는
jet·torsion·events까지 있는 인증서만 판정으로 셉니다. ④ 정지 7행의 젯 캐시(행당 1.1~1.4 GB)는 ④ 검증에
jet·torsion만 필요하므로 배치 종료 후 삭제했고(`cache*.jsonl` 잔여 0개), 인증 954의 캐시는 `batch_prove.py`가
자동 삭제했습니다.

**재현 명령.**

```bash
cd three-body-kam
for n in 954 879 664 665 283 904 905 856; do
  python3 batch_prove.py $n --stage plan --workers 4 --limit 250 --width 1e-29 --engine fast
done
cd batch_results/work
sh run17.sh 240 879,954,665,664 4        # 1순위, 반복 호출로 이어서
sh run17.sh 240 904,905,856,283 4        # 2순위
python3 twist17.py 954                    # 독립 ④
python3 indep17.py 250 4 954              # 독립 ① (1,000스텝 체크포인트 재개)
```

### 5.18 18차 배치 결과 (2026-12-18 09:19 ~ 12:48) — 8행 전부 판정, 7행 4/4 인증, 702만 ④에서 정지

**무엇을 돌렸나.** 17차 §8의 1순위 네 행 **836 · 935 · 702 · 701**(단독 2행 + 사본 쌍 1쌍)과 2순위 사본 쌍
두 개 **645/644 · 483/482**를 사슬 폭 1e−29로 새로 계획해 `fast_engine`으로 돌렸습니다. 계획은 §8-9의 지시대로
**4행씩 병렬**(행당 단일 코어)로 두 라운드에 끝냈고(09:19~09:29, 8행 193,271스텝), 빌드는 **1레인×4워커**로
한 행씩 순차 처리했습니다(09:29~12:48). 계획 스텝은 float 추정의 **2.76~2.92배**로 15~17차(2.47~2.92)와 같은
범위이고, **미판정 행은 없습니다.**

**결과 — 7행 4/4 인증, 702만 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 935 | Figure8 | 0.5442 | 28,447 | 510 | 7.05e−08 | 3.9e−31 | 1.7845442878 | 1.9741987647 | 0.0258 | 2.22e−03 | [−5.8083e8, −5.7989e8] | 1.61e−03 | 4.5e−08 | **CERTIFIED** |
| 836 | Figure8 | 0.3877 | 28,352 | 486 | 1.25e−07 | 4.8e−31 | −1.4631098249 | 1.8127343685 | 0.1873 | 6.94e−02 | [+4.0332e8, +4.0724e8] | 9.66e−03 | 3.1e−06 | **CERTIFIED** |
| 701 | Figure8 (702) | 0.5135 | 25,404 | 450 | 3.23e−07 | 3.7e−31 | −1.9634874474 | 1.9924497998 | 7.55e−03 | 1.38e−02 | [−6.7885e12, −6.7368e12] | 7.65e−03 | 4.5e−08 | **CERTIFIED** |
| 702 | Figure8 (701) | 0.5135 | 24,381 | 450 | 6.39e−05 | 1.5e−30 | −1.9634874474 | 1.9924497998 | 7.55e−03 | 1.38e−02 | ±4.3210e12 | **0 포함** | 9.9e−07 | ④ FAIL |
| 644 | Figure8 (645) | 0.5696 | 23,284 | 432 | 1.92e−07 | 3.1e−31 | 1.8555110019 | 1.9938161522 | 6.18e−03 | 1.25e−02 | [−1.2742e9, −1.2633e9] | 8.61e−03 | 1.6e−09 | **CERTIFIED** |
| 645 | Figure8 (644) | 0.5696 | 22,748 | 432 | 3.32e−08 | 6.8e−31 | 1.8555110019 | 1.9938161522 | 6.18e−03 | 1.25e−02 | [−9.8539e8, −9.8510e8] | 2.93e−04 | 3.1e−08 | **CERTIFIED** |
| 482 | Figure8 (483) | 0.5362 | 20,357 | 372 | 2.05e−07 | 2.8e−31 | −1.2797031166 | 1.9942033770 | 5.80e−03 | 1.21e−02 | [−1.9061e8, −1.9056e8] | 2.86e−04 | 1.9e−07 | **CERTIFIED** |
| 483 | Figure8 (482) | 0.5362 | 20,298 | 372 | 1.36e−06 | 2.9e−31 | −1.2797031166 | 1.9942033770 | 5.80e−03 | 1.21e−02 | [−1.8644e8, −1.8572e8] | 3.87e−03 | 1.8e−08 | **CERTIFIED** |

합계 **8행 193,271스텝 · 교차 3,504회, 그중 인증 7행(168,890스텝 · 교차 3,054회)**. 여덟 행이 모두 Figure8
영역이고, Krawczyk 비율은 3.3e−08(645)~1.36e−06(483)로 16~17차 인증 행들의 범위(3.2e−08~1.07e−06) 안입니다.
**이 배치의 인증률 7/8은 12차(5/8) 이후 가장 높습니다.**

**④ 사전 기록 — 문턱 없이 8/8 적중(누적 35/35).**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 935 | 상대 폭 1.61e−03 → 기록 | PASS |
| 836 | 상대 폭 9.66e−03 → 기록 | PASS |
| 701 | 상대 폭 7.65e−03 → 기록 | PASS |
| 702 | **0 포함 → 실패 예정** | FAIL |
| 644 | 상대 폭 8.61e−03 → 기록 | PASS |
| 645 | 상대 폭 2.93e−04 → 기록 | PASS |
| 482 | 상대 폭 2.86e−04 → 기록 | PASS |
| 483 | 상대 폭 3.87e−03 → 기록 | PASS |

통과 상한은 15차 729의 0.311 그대로이고, 이번 인증 7행의 상대 폭은 2.9e−04~9.7e−03로 그보다 세 자릿수
작습니다. 702는 deg-3 jet 상대 폭이 9.9e−07로 인증 행들(1.6e−09~3.1e−06)과 겹치는데도 det D가 대칭으로
벌어졌습니다 — **jet 폭 하나로도 ④가 결정되지 않는다**는 11차의 판독(323이 인증 508과 겹침)이 재현됐습니다.

**관측 — 사본 쌍 세 쌍이 서로 다른 방향을 가리켰습니다.**

| 사본 쌍 | 판정 | det D 상대 폭 | 3차 jet 중앙 상대반폭 |
|---|---|---|---|
| 701 / 702 | 인증 / 정지 | 7.65e−03 / **0 포함**(±4.32e12) | 4.5e−08 / 9.9e−07 (22배) |
| 644 / 645 | 인증 / 인증 | 8.61e−03 / 2.93e−04 (29배) | 1.6e−09 / 3.1e−08 (19배) |
| 482 / 483 | 인증 / 인증 | 2.86e−04 / 3.87e−03 (13.5배) | 1.9e−07 / 1.8e−08 (11배) |

17차까지 사본 쌍은 "판정이 같고 외피만 다르다"(954/955, 664/665, 904/905, 864/865 등)와 "판정이 갈린다"
(323/324, 443/444, 958/959, 686/687)가 섞여 있었고, 갈린 사례의 원인은 매번 jet 봉인 폭이었습니다.
18차는 **같은 궤도의 jet 폭이 22배 벌어진 경우에만 판정이 갈렸고, 11~19배 벌어진 두 쌍은 판정이 같았습니다.**
즉 사본 쌍은 ④의 재현성 시험이 아니라 **jet 봉인 폭에 대한 통제 실험**로 읽어야 합니다.

**후보 순위표는 이번에도 ④를 예측하지 못했습니다 — 이번에는 반대 방향에서.** 17차 §8은 836(여유 0.187)을
1순위로, 482/483(0.0058)을 2순위 마지막으로 두었는데 여덟 행 중 일곱이 닫혔습니다. 14~17차에서 ④로 멈춘
행들의 여유는 0.006~1.34로 이번 인증 행들의 범위(0.0058~0.187)를 모두 포함합니다. 따라서 **스크리닝
여유는 ④의 필요조건도 충분조건도 아니며**, ④를 가르는 값은 여전히 `finish` 뒤에야 보이는 jet 봉인 폭과
det D 외피입니다(§8-3).

**비용과 처리량.** 계획 8행 193,271스텝을 09:19~09:29의 **10분**(4행 병렬 두 라운드, 행당 5,000~5,600스텝/분)에
끝냈고, 빌드·검증·정규형·events는 09:29~12:48의 **3시간 19분**이었습니다. 처리량은 **약 980~1,120스텝/분**
(1레인×4워커)으로 17차의 900~1,500스텝/분 범위 안이고, 같은 시각 호스트 `load average`는 1.0~3.0이었습니다.
행별 인증 완료 시각은 935 09:58, 836 10:27, 701 10:51, 702 11:17, 644 11:43, 645 12:06, 482 12:28, 483 12:48입니다.
**계획이 빌드보다 훨씬 싸다**는 점이 이번에 분명해졌습니다 — 8행 계획 10분 대 빌드 3시간 19분.

**실행기 변경 없음.** `work/drive18.py`는 `drive17.py`의 사본이고(실행 이름·로그 이름만 변경), 17차에 넣은
`batch/plan.py`의 원자적 체크포인트를 그대로 씁니다. 새로 만든 것은 `work/run18.sh`, `status18.py`, `prog18.py`,
`gather18.py`, `twist18.py`, `indep18.py`, `stage1_record18.py`, `stage4_add_batch18.py`, `summary18.py`,
`doc18.py`입니다. 이번 배치에서 계획·빌드 산술, 단계 정의, 산출 `plan{n}.json`·`jet{n}.json` 형식은 하나도
바뀌지 않았습니다.

**중간 산출물.** 스텁 인증서는 **0개**입니다(8행 전부 판정에 도달). ④ 정지 702의 젯 캐시(`cache702.p*.jsonl`,
1.1 GB)는 ④ 검증에 jet·torsion만 필요하므로 배치 종료 후 삭제했고, 인증 7행의 캐시는 `batch_prove.py`가
자동 삭제했습니다(`cache*.jsonl` 잔여 0개). 702의 `jet702.json`·`torsion702.json`·`events702.json`은 재현용으로
남겼습니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
for n in 836 935 702 701; do ( cd row$n && PYTHONPATH=/workspace/three-body-kam/batch:/workspace/three-body-kam/fast_engine \
  python3 -u ../../../batch/plan.py $n 30 200 1e-29 ) & done; wait      # 1순위 4행 병렬
for n in 645 644 483 482; do ( cd row$n && PYTHONPATH=/workspace/three-body-kam/batch:/workspace/three-body-kam/fast_engine \
  python3 -u ../../../batch/plan.py $n 30 200 1e-29 ) & done; wait      # 2순위 4행 병렬
sh run18.sh 250 "935,836,701,702,644,645,482,483" 4                    # 1레인×4워커, 반복 호출로 이어서
python3 twist18.py 935,836,701,644,645,482,483                         # 독립 ④
python3 indep18.py 235 4 935,836,701,644,645,482,483                   # 독립 ① (행별 재개)
```

### 5.19 19차 배치 결과 (2026-12-18 13:50 ~ 16:14) — 최종 6행 전부 판정, 4행 4/4 인증, 249·250은 ④에서 정지

**무엇을 돌렸나.** 18차 §8의 지시대로 110행 후보 풀의 마지막 viable 6행 **929 · 940 · 705 · 706 · 249 · 250**을
사슬 폭 1e−29로 새로 계획해 `fast_engine`으로 돌렸습니다. 계획은 **4행+2행 병렬** 두 라운드(13:50~13:58,
6행 134,654스텝, 8분 27초), 빌드는 **1레인×4워커**로 긴 행 우선(929 → 940 → 705 → 706 → 249 → 250) 순차
처리했습니다(13:59~16:13, 2시간 14분). 계획 스텝은 float 추정의 **2.78~2.93배**(15~18차 2.47~2.92와 같은
범위)이고, **미판정 행은 없습니다.**

**결과 — 4행 4/4 인증, 249·250은 ④ 정지.**

| row | 영역 (짝) | ρ | 스텝 | 교차 | K/r | 최대 링크 편차 | s₁ | s₂ | 여유 | 최소 각 간격 | det D | det D 상대 폭 | 3차 jet 중앙 상대반폭 | 판정 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 929 | Figure8 | 0.5247 | 27,578 | 510 | 8.77e−07 | 1.3e−30 | 1.7703123609 | 1.9931080719 | 6.89e−03 | 1.32e−02 | [−7.7052e8, −7.6397e8] | 8.54e−03 | 7.4e−07 | **CERTIFIED** |
| 940 | Figure8 | 0.5850 | 27,515 | 510 | 1.09e−07 | 4.0e−31 | 1.9537168538 | 1.9973908553 | 2.61e−03 | 8.13e−03 | [−8.4021e7, −8.2933e7] | 1.30e−02 | 6.9e−08 | **CERTIFIED** |
| 705 | Figure8 (706) | 0.5374 | 25,124 | 450 | 9.69e−07 | 3.4e−31 | 0.3560133350 | 1.9956307899 | 4.37e−03 | 1.05e−02 | [−1.3837e9, −1.3796e9] | 2.96e−03 | 1.6e−07 | **CERTIFIED** |
| 706 | Figure8 (705) | 0.5374 | 24,218 | 450 | 2.82e−05 | 1.0e−30 | 0.3560133350 | 1.9956307899 | 4.37e−03 | 1.05e−02 | [−9.1893e8, −9.0971e8] | 1.01e−02 | 4.9e−07 | **CERTIFIED** |
| 249 | Figure8 (250) | 0.4846 | 15,372 | 276 | 4.41e−05 | 1.9e−31 | −1.9942807366 | 1.9946498043 | 5.35e−03 | 7.90e−04 | [−1.9825e14, +1.9386e14] | **0 포함** | 6.5e−07 | ④ FAIL |
| 250 | Figure8 (249) | 0.4846 | 14,847 | 276 | 1.98e−04 | 6.4e−31 | −1.9942807366 | 1.9946498043 | 5.35e−03 | 7.90e−04 | [−7.2619e15, +7.2588e15] | **0 포함** | 4.8e−06 | ④ FAIL |

합계 **6행 134,654스텝 · 교차 2,472회, 그중 인증 4행(104,435스텝 · 교차 1,920회)**. 여섯 행이 모두 Figure8
영역이고, syzygy 단어는 전부 `213` 반복입니다. 인증 4행의 Krawczyk 비율은 1.09e−07(940)~2.82e−05(706)로
전체 인증 행의 범위(5.1e−13~4.44e−05) 안에 듭니다(706의 2.82e−05는 18차 인증 7행의 최댓값 1.36e−06보다
한 자릿수 크고, 728·729의 2.6~3.1e−05와 같은 자릿수입니다). 최대 사슬 링크 편차는 1.04e−30 이하입니다.

**④ 사전 기록 — 문턱 없이 6/6 적중(누적 41/41).**

| row | 사전 기록(events 전) | 실제 ④ |
|---|---|---|
| 929 | 상대 폭 8.54e−03 → 기록 | PASS |
| 940 | 상대 폭 1.30e−02 → 기록 | PASS |
| 705 | 상대 폭 2.96e−03 → 기록 | PASS |
| 706 | 상대 폭 1.01e−02 → 기록 | PASS |
| 249 | **0 포함 → 실패 예정** | FAIL |
| 250 | **0 포함 → 실패 예정** | FAIL |

통과 상한은 15차 729의 0.311 그대로이고, 이번 인증 4행의 상대 폭은 2.96e−03~1.30e−02로 그보다 한 자릿수
이상 작습니다. 249의 det D는 [−1.9825e14, +1.9386e14], 250은 [−7.2619e15, +7.2588e15]로 둘 다 0을 안는
대칭에 가까운 외피입니다.

**관측 1 — 두 사본 쌍이 반대 방향의 대조군입니다.**

| 사본 쌍 | 판정 | det D 상대 폭 / 외피 | 3차 jet 중앙 상대반폭 | 비고 |
|---|---|---|---|---|
| 705 / 706 | 인증 / 인증 | 2.96e−03 / 1.01e−02 (3.4배) | 1.56e−07 / 4.93e−07 (3.2배) | det D 중점 −1.382e9 대 −9.143e8(1.5배), 둘 다 닫힘 |
| 249 / 250 | 정지 / 정지 | **0 포함** (외피 폭 3.92e14 대 1.452e16, 37배) | 6.50e−07 / 4.76e−06 (7.3배) | `uniform_cubic_radius` 0.196 대 3.97(20배) |

705/706은 18차의 644/645(jet 19배·det D 상대 폭 29배 차이로 둘 다 인증)보다 훨씬 좁은 간격에서 둘 다
닫혔고, 249/250은 17차의 664/665처럼 **둘 다** 정지했습니다. 즉 사본 쌍의 판정은 jet 봉인 폭과 외피 폭만으로
결정되지 않으며, 이번 배치도 **④를 가르는 문턱을 한 점 더 좁히는 데 그쳤습니다**(§8).

**관측 2 — 249/250은 ③ 간격이 작은데도 ③을 통과하고 ④에서 멈췄습니다.** 두 행의 s₁ −1.9942807366,
s₂ 1.9946498043, 여유 5.35e−03은 18차 701/702(7.55e−03)와 같은 자릿수이고, 스펙트럼은 2:2 근공명
(−2,−2)에 가까워 ③ 최소 각 간격이 **7.90e−4**(인증 행 중 403/404의 2.25e−4 다음으로 작음)입니다.
③은 그 간격으로 통과했지만(2차 나눗셈 최소 0.0731), ④의 det D는 0을 안았습니다 — 3차 jet 반 폭이 1e−6대
(249 6.5e−7, 인증 행들과 같은 자릿수)인데도 그렇습니다. **④ 정지의 원인은 jet 붕괴 하나로 설명되지
않는다**는 11차의 판독(323/324)이 여기서도 재현됐습니다.

**후보 풀 마감 — 110행 viable 풀이 닫혔습니다.** 스크리닝이 뽑은 110행의 viable 후보 중 이 배치까지
**110행 전부가 판정**됐고, 그중 **90행 인증 · 20행 ④ 정지**입니다(정지 20행은 전부 `4_twist`). 이로써
1차 viable 후보 풀에서 더 돌릴 행은 없습니다. 남은 인증 확대의 길은 새 후보가 아니라 ④ 자체를 넓히는
것입니다(§8).

**비용과 처리량.** 계획 6행 134,654스텝을 두 라운드(4행 13:50~13:55, 2행 13:55~13:58)로 **8분 27초**에
끝냈고(행당 5,200~5,600스텝/분), 빌드·검증·정규형·events는 13:59~16:13:37의 **2시간 14분**이었습니다.
빌드 처리량은 라운드마다 **1,210~1,335스텝/분**(1레인×4워커)이었고, 같은 시각 호스트 `load average`는
0.2~1.5였습니다. 행별 완료 시각은 929 14:28:05, 940 14:54:24, 705 15:20:50, 706 15:43:59, 249 15:59:14,
250 16:13:37입니다.

**실행기 변경 없음.** `work/drive19.py`는 `drive18.py`의 사본이고(실행 이름·로그 이름만 변경), 계획은
`work/plan19.sh`로 행별 병렬 실행했습니다(행별 `rows.json`은 작업 트리에 이미 있는 971행 카탈로그 사본).
새로 만든 것은 `work/plan19.sh`, `run19.sh`, `status19.py`, `prog19.py`, `gather19.py`, `twist19.py`,
`indep19.py`, `stage1_record19.py`, `stage4_add_batch19.py`, `summary19.py`, `doc19.py`입니다. 이번 배치에서
계획·빌드 산술, 단계 정의, 산출 `plan{n}.json`·`jet{n}.json` 형식은 하나도 바뀌지 않았습니다.

**중간 산출물.** 계획·빌드만 끝난 행에는 잠시 `verdict: FAILED / failed_stage: 1_existence`(사유 "no jet file")
**스텁 인증서**가 남았고(929·940·705·706·249·250에서 관찰), verify·finish·events를 지나 최종 인증서로
덮였습니다. 최종 6개 인증서에는 스텁이 없습니다. ④ 정지 249·250의 젯 캐시(`cache249.p*.jsonl`,
`cache250.p*.jsonl`, 행당 약 1.1 GB)는 ④ 검증에 jet·torsion만 필요하므로 독립 검증 후 삭제했고, 인증 4행의
캐시는 `batch_prove.py`가 자동 삭제했습니다(`cache*.jsonl` 잔여 0개). 249·250의 `jet`·`torsion`·`events`는
재현용으로 남겼습니다.

**재현 명령.**

```bash
cd three-body-kam/batch_results/work
sh plan19.sh 225 929 940 705 706                                   # 1라운드 4행 병렬(체크포인트 재개)
sh plan19.sh 225 249 250                                           # 2라운드 2행 병렬
sh run19.sh 250 "929,940,705,706,249,250" 4                        # 1레인×4워커, 반복 호출로 이어서
python3 twist19.py 929,940,705,706                                 # 독립 ④
python3 indep19.py 235 4 929,940,705,706                           # 독립 ① (행별 재개)
python3 stage1_record19.py 929,940,705,706
python3 stage4_add_batch19.py 929,940,705,706,249,250
python3 summary19.py && python3 doc19.py
```

---

## 6. 전체 독립 검증 (2026-12-15 시작, 2026-12-19 갱신)

인증된 **110개 궤도 전부**(배치 109 + release row 6)를, 프로듀서 모듈을 하나도 import하지 않는 두 번째 구현으로
다시 계산했습니다. 결과는 `batch_results/INDEPENDENT_CHECK.json`, 입력 증거는 `batch_results/independent/`입니다.
(경로는 작업 트리 기준입니다. GitHub 배포본에서는 엔진과 `verify_twist.py`가 저장소 루트에 있습니다.)

| 단계 | 검증기 | 무엇을 다시 계산하나 | 통과 | 거절/미확정 |
|---|---|---|---|---|
| ① | `batch/independent_batch.py` v2-2026-12-18 (전달본 `independent.py`에서 출발한 별도 235 bit 고정소수점 구현; 관 미포함 변분 다항식 D=45, 재중심 프레임 사슬, 쌍대 평가 병합 — §6.18) | 존재·유일성(Krawczyk), 교차수, 축소 주기가 주장 안에 있는지 | **110/110** (거절 0, 미실행 0) | 0 |
| ④ | `astra_delivery/HHT6/verify_twist.py` (무수정, `run(n, folder)`) | 3차 twist det D를 실제 심플렉틱 구성으로 재유도 | **106/110** (32/32 검사, row 1은 37/37) | **4/110** 미확정 (row 10, row 412, row 685, row 644) |

(①·④의 허용치와 행별 통계는 `INDEPENDENT_CHECK.json`의 행별 `stage1`·`summary`·`stage1_stats`에, ④의
미확정 4건의 원인은 §6.2·§6.8·§6.12에 있습니다. §6.1·§6.5~§6.17의 ① 거절 기록은 v1 검증기 시점의 이력이며
§6.18의 v2 재검증으로 대체되었습니다.)

### 6.1 단계 ① — Krawczyk 거절 27건 (수치 그대로)

| row | K 외피 / box 비율 | 체인 허용치 | 근거 |
|---|---|---|---|
| 2 | 4.674 | 1e−29 | |
| 10 | 1.075 | 1e−29 | 배치에서 가장 좋은 조건 |
| 34 | 2.138e4 | 1e−29 | |
| 35 | 1.030e4 | 1e−29 | |
| 36 | 980.7 | 1e−29 | |
| 37 | 764.9 | 1e−29 | |
| 40 | 2.474e4 | 1e−29 | |
| 41 | 1.224e4 | 1e−29 | |
| 72 | 106.3 | 1e−29 | |
| 105 | 6.574e5 | 1e−28 | |
| 107 | 2.321e6 | (기록 없음) | 배치 4 |
| 162 | 7.968e4 | 1e−29 | |
| 163 | 1.881e6 | 1e−26 | |
| 191 | 2.715e7 | 1e−27 | 배치 4 |
| 192 | 5.553e6 | 1e−28 | 배치 4 |
| 195 | 6.352e7 | 1e−28 | 배치 5 |
| 212 | 5.076e6 | 1e−26 | |
| 240 | 2.430e4 | 1e−29 | |
| 261 | 1.664e6 | 1e−28 | 배치 4 |
| 262 | 2.039e6 | 1e−27 | 배치 5 |
| 308 | 4.289e8 | 1e−26 | |
| 309 | 1.226e9 | 1e−25 | |
| 546 | 2.043e9 | 1e−24 | |
| 926 | 8.968e11 | 1e−22 | 배치 5, 사상 최대 |
| 927 | 9.565e10 | 1e−22 | 배치 5 |
| 4 | 2.760e8 | (기록 없음) | 6차, 첫 시도에서 바로 Krawczyk 거절 |
| 196 | 2.855e7 | 1e−28 | 6차, 235 bit 체인이 1e−28에서 닫힘 |

통과한 3개는 교차수를 그대로 재현했습니다(row 1: 6, row 6: 42, row 11: 48).

**원인 (기록)**. 거절문의 비율은 이 검증기 자신이 계산한 K 외피 반경을 인증서가 쓰는 box 반경(1e−35)으로
나눈 값입니다. K 외피가 box보다 넓으면 포함(inclusion)이 성립하지 않아 Krawczyk 정리가 닫히지 않습니다.
비율이 궤도 길이와 함께 자라는 것은 이 검증기의 235 bit 고정소수점 체인이 5천~2.8만 스텝을 지나며
누적한 격자오차 때문입니다(체크포인트에서 실패한 지점의 실측 누적 편차가 1e−29 ~ 1e−23).
5차의 두 장기 행(926·927)은 **1e−22에서만 사슬이 닫혔고**, 그보다 더 느슨하게(1e−21) 두면 검증기 자신의
Gronwall 검사가 깨집니다(`('Gronwall', 2, 603)`). 즉 1e−22는 이 검증기가 받아들이는 가장 느슨한 허용치이고,
그 상태에서 Krawczyk 검사가 거절했습니다(9.6e10 / 9.0e11). 드럴해서 더 좁히면 사슬이 닫히지 않고
(1e−24: 926은 24,689번째 링크에서 1.089e−24, 927은 25,051번째에서 1.017e−24) 더 느슨하게 두면 Gronwall이 깨지므로,
이 두 행에 대해 이 검증기로 ①을 닫을 구간은 존재하지 않습니다. **통과로 처리하지 않았습니다.**
**같은 궤도, 같은 box에서 인증서 자체의 Krawczyk 비율은 1e−13 ~ 1e−5로 전부 < 1**입니다
(`BATCH_SUMMARY.json`의 `krawczyk_ratio`). 따라서 이 거절은 인증서와 모순되지 않고, 독립 검증기의 산술
한계를 기록한 것입니다. **통과로 처리하지 않았습니다.**

**시도했지만 적용하지 않은 우회**: box를 2×비율로 넓히면 라운드가 성립하는지 — 실측해 보니 초기 오프셋이 box 폭에
비례해서 커지고(예: row 163, box 1e6배 → 체인 편차 1.0e−26) 체인 허용치까지 같이 올려야 합니다. 그렇게 얻는 것은
1e−28 수준 box의 더 약한 명제이므로 적용하지 않았습니다. ①의 이중 검증을 20개 전부로 넓히려면 상자 반경을
검증기 자신이 달성하는 외피 폭에 맞춰 다시 설계해야 합니다(§8-4).

### 6.2 단계 ④ — row 10 미확정 1건

row 10만 32개 검사 중 **"det D, angular drift"** 하나가 떨어졌습니다. 검증기가 256 bit에서 계산한 det D 구간이
**[−306.39, +61.42]**로 0을 걸어 부호를 확정하지 못했습니다. 인증서 자체 det D는 [−157691.14, −87296.10]로
부호는 정해져 있으나 폭이 70,395(상대폭 45~80%)로 배치에서 가장 무겁고, 같은 단계의 Krawczyk 비율도 4.4e−5·
K-box 비율 1.075로 row 10이 이 배치의 최약 고리입니다. 나머지 29개는 검사 전항 통과입니다.

### 6.3 row 10 ④ 고비트 재확인 (512 bit)

3차 독립 검증이 남긴 미확정 1건(row 10)을 정밀도를 올려 다시 쟀습니다. 전달본 `astra_delivery/HHT6/verify_twist.py`를
**바이트 그대로** 불러오고(sha256 `8787f846…`), 모듈 상수 `PREC`만 512로 바꿔 `run(10, folder)`를 실행했습니다(소스 편집
없음, 입력은 `jet10.json`·`torsion10.json` 사본이라 원본 증거는 그대로). 결과는 **31/32 통과, 실패 1건이 256 bit와 동일**합니다.

| 판독 (같은 실행의 두 판독) | 256 bit | 512 bit | 인증서 자체 |
|---|---|---|---|
| det D, angular drift | [−306 405.94, 61 418.69], 폭 367 824.6 | [−306 405.94, 61 418.69], 폭 367 824.6 | — |
| det D, Hamiltonian Hessian | [−166 402.40, −78 584.85] | [−166 402.40, −78 584.85] | [−157 691.14, −87 296.10] |

두 비트 크기의 구간이 끝점까지 2e−4 이내로 같습니다. 즉 **미확정은 검증기 산술 정밀도의 한계가 아니라 입력 jet 상자 폭이
정규형의 조건수로 증폭된 결과**이므로 비트를 더 올려도 해소되지 않습니다. 같은 실행의 두 번째 판독(Hamiltonian Hessian)은
det D 부호를 완전히 정하고 그 구간이 인증서 구간과 겹칩니다. **집계는 바꾸지 않았습니다** — 전달본 검증기의 PASS는 두 판독을
모두 요구하므로 ④는 여전히 "29/30 통과, row 10 미확정"이고, 이 재확인은 `INDEPENDENT_CHECK.json`의
`stage4_higher_precision`에 별도로 기록했습니다(증거: `batch_results/independent/row10_twist_higher_bits.json`).

### 6.4 단계 ① — 정밀도를 올린 재검증 (2026-12-15)

전달본 단일 궤도 검증기 `independent.py`에서 두 설정만 바꿔 1·2차 배치 10행을 다시 돌렸습니다.
작업 정밀도 235 → 400 bit, `path()`의 시험 관 1e−21 → 1e−27입니다. 관은 같은 Gronwall 검사로 확인되고,
통과 기준은 하나도 바꾸지 않았습니다. 인증서와 그 판정도 그대로입니다.

| 상태 | 행 |
|---|---|
| 235 bit에서 독립 검증 통과 (§6) | 1, 6, 11 |
| 올린 설정에서만 통과 | 10, 36, 37, 40, 41, 72, 105 |
| 두 설정 모두 거절 (엔진 인증만 있음) | 2 (Gronwall, 128스텝), 34, 35 (Krawczyk) |
| 올린 설정 미실행 (235 bit 거절) | 107, 162, 163, 191, 192, 195, 212, 240, 261, 262, 308, 309, 546, 926, 927, 4, 196 |

이로써 단계 ①을 독립 검증기로 닫은 행은 30개 중 **10개**입니다. 6차의 4·196은 235 bit에서 Krawczyk 비율 2.76e8·
2.86e7로 거절되어 올린 설정으로 다시 돌리지 않았습니다 — 이 거절은 상자 폭·정밀도와 무관한 **수축 인자**
(검증기 자신의 체인 외피/박스 비율)이므로 400 bit로도 바뀌지 않는다는 것이 §6.1의 판독입니다. 2·34·35행은 엔진 인증만 있는 행으로 구분하고,
5차의 195·262·926·927은 올린 설정으로 아직 돌리지 않았습니다(235 bit에서 4행 모두 거절, §6.1).

**축척 사본.** 10/11, 34/35, 36/37, 40/41, 162/163, 191/192, 308/309에 4·5차의 **261/262**와 **926/927**을 더한
아홉 짝은 s₁, s₂, ③ 간격이 같고 `T·|E|^{3/2}`가 10자리까지 일치해(261/262 = 443.36804395015747,
926/927 = 785.0558662573644, 상대차 0) 뉴턴 축척으로 같은 궤도입니다. 6차의 **195/196**도 열 번째 짝입니다
(s₁ = 1.0039239096, s₂ = 1.9112583951이 두 행에서 10자리까지 같고 `T·|E|^{3/2}`가 일치).
그래서 세는 29행은 **서로 다른 궤도 19개**(release row 6을 넣으면 30행·20궤도),
문헌에 결과가 없는 27행은 **서로 다른 궤도 17개**입니다.

**③ 간격.** 엔진의 ③은 4차 이하 약수 간격이 0이 아님을 요구합니다. 1행(0.0084), 34/35(0.0046), 36/37(0.0042),
40/41(0.0026), 212(0.0054), 546(0.0089), 그리고 5차의 926/927(0.0047)은 최소 각 간격이 0.01보다 작습니다.
0.01 여유를 기준으로 삼는 독자를 위해 따로 적습니다.

### 6.5 7차 신규 인증 2행의 독립 검증 (313·353)

| row | ④ (verify_twist) | ① (독립 235비트 Krawczyk) | 사용한 사슬 허용치 | K 외피 / box |
|---|---|---|---|---|
| 313 | **PASS 32/32** (30 ms) | 거절 (Krawczyk) | 1e−25 | 6.20e+8 |
| 353 | **PASS 32/32** (20 ms) | 거절 (Krawczyk) | 1e−25 | 2.26e+9 |

**① 이 거절에 이른 경로를 그대로 적습니다.** 235비트 사슬은 전달본의 기본 허용치 1e−29에서 **링크 9,619,
편차 1.0206e−29**로 거절됐고, 한 자릿수 위인 1e−28에서는 **링크 16,414, 1.0046e−28**, 1e−27에서는
**링크 16,484, 1.0587e−27**로 또 거절됐습니다(허용치를 넓히면 상자도 넓어져 편차가 같이 자라는 구조).
1e−25에서야 16,580스텝 사슬이 끝까지 닫혔고, 그 상태의 Krawczyk 검사가 6.20e+8배로 거절했습니다.
353은 1e−25에서 사슬이 닫혔고(1e−29·1e−28·1e−27에서의 사슬 시도는 실행 예산에 걸려 끝까지 가지 못했습니다),
그 상태의 Krawczyk 검사가 2.26e+9배로 거절했습니다. 즉 353의 1e−25는 "그 아래에서도 닫힌다"는 것을
배제한 값이 아니라, **실제로 시도해 닫힌 가장 좁은 값**입니다. 이는 926·927(1e−22에서만 닫힘)과 같은
"검증기 자신의 누적 격자오차" 한계이며, **통과로 세지 않았습니다**. 인증서 자체의 Krawczyk 비율은
313이 7.5e−8, 353이 3.7e−7로 1보다 한참 작습니다.

**집계(7차 시점).** ④ **41/42 통과 · 1 미확정**(row 10), ① **3/42 통과 · 39 거절**(최신 누적은 ④ 58/60·① 3/60, §6.8과 `INDEPENDENT_CHECK.json`). 7차에서 새로
인증한 313·353과 8차의 10행은 ④가 닫혔고 ①은 전부 거절로 기록됐습니다. 7차의 32·17과 1~6차 실패
행은 인증서가 FAILED이므로 독립 ①·④ 대상이 아닙니다.

### 6.6 8차 신규 인증 10행의 독립 검증 (2026-12-16)

| row | ④ (verify_twist) | ① (독립 235비트 Krawczyk) | 사슬이 닫힌 허용치 | K 외피 / box |
|---|---|---|---|---|
| 511 | **PASS 32/32** (18 ms) | 거절 (Krawczyk) | 1e−25 | 2.19e+9 |
| 71 | **PASS 32/32** | 거절 (Krawczyk) | 1e−29 (전달 기본값) | 1.72e+2 |
| 300 | **PASS 32/32** | 거절 (Krawczyk) | 1e−27 | 1.46e+9 |
| 405 | **PASS 32/32** | 거절 (Krawczyk) | 1e−24 | 3.26e+10 |
| 406 | **PASS 32/32** | 거절 (Krawczyk) | 1e−25 | 1.83e+9 |
| 352 | **PASS 32/32** (69 ms) | 거절 (Krawczyk) | 1e−26 | 1.72e+9 |
| 350 | **PASS 32/32** | 거절 (Krawczyk) | 1e−26 | 5.34e+8 |
| 351 | **PASS 32/32** | 거절 (사슬, 1e−26에서 링크 16,539 편차 1.0003e−26) | 1e−26 (시도한 가장 좁은 값) | — |
| 402 | **PASS 32/32** | 거절 (Krawczyk) | 1e−24 | 3.68e+9 |
| 401 | **PASS 32/32** | 거절 (Krawczyk) | 1e−23 | 2.29e+11 |

**① 거절 경로를 행별로 그대로 적었습니다**(측정 문자열은 `INDEPENDENT_CHECK.json`). 대표적으로 406은
1e−29(링크 12,508, 1.0486e−29) → 1e−28(14,786, 1.0033e−28) → 1e−27(16,547, 1.0005e−27) →
1e−26(17,189, 1.0113e−26)에서 모두 사슬이 거절됐고 1e−25에서야 닫혀 Krawczyk가 1.83e+9로 거절했습니다.
350은 1e−29·1e−28·1e−27에서 거절, 1e−26에서 닫힘·Krawczyk 5.34e+8. 401은 1e−23까지 올려야 사슬이 닫혔고
Krawczyk 2.29e+11. 이는 인증서의 성질이 아니라 **235비트 고정소수점 사슬 자체의 누적 격자오차**이며
(인증서의 Krawczyk 비율은 같은 1e−35 상자에서 8.7e−9~2.6e−7), 통과로 세지 않았습니다.

**④는 10행 전부 32/32로 닫혔습니다.** 각 행의 독립 det D 구간이 인증서 구간과 겹칩니다(예: 511
−18153999.80±2.23e4, 313과 같은 방식의 real-symplectic 재계산). 352의 경우 독립 검증기 자체의 det D는
−1036930801.26±1.28e5로 인증서 [−1.037058e9, −1.036804e9] 안에 들어갑니다.

### 6.7 9차 신규 인증 10행과 지명 4행의 독립 검증 (2026-12-16)

무수정 `astra_delivery/HHT6/verify_twist.py`(④)를 9차 10행 전부에 돌렸고, **10행 모두 32/32 PASS**입니다
(각 행 det D 구간이 인증서와 겹침. 예: row 124 독립 −393975592275.92±1.67e8 vs 인증서
[−3.9414e11, −3.9381e11]). 누적은 **52궤도 중 51개 통과, row 10만 미확정**입니다(§6.2, 512 bit 재확인도 같은
구간).

235비트 독립 ①(`batch/independent_batch.py`)은 **9차 10행 전부 거절**입니다. 사슬 자체는 허용치를 한 단계
올려 닫혔고(대개 1e−27, 123·124는 자동 상향으로 1e−28), 그 상태에서 Krawczyk가 다음 비율로 거절했습니다:

| row | K 외피 / box | 사용 허용치 |
|---|---|---|
| 194 | 1.05e+05 | 1e−27 |
| 126 | 1.89e+05 | 1e−27 |
| 67 | 5.36e+02 | 1e−27 |
| 68 | 7.51e+02 | 1e−27 |
| 200 | 1.70e+06 | 1e−27 |
| 125 | 4.94e+06 | 1e−27 |
| 193 | 9.33e+06 | 1e−27 |
| 199 | 2.71e+07 | 1e−27 |
| 124 | 7.31e+07 | 1e−28 |
| 123 | 1.53e+08 | 1e−28 |

8차와 같은 성질입니다: 인증서의 Krawczyk 비율은 같은 1e−35 상자에서 1.6e−08~4.3e−06인데, 235비트 독립
검증기는 16,000~21,000스텝을 누적한 뒤에는 자기 사슬 폭을 두 자릿수 이상 넓혀야 사슬이 닫히고, 그 넓어진
사슬에서는 Krawczyk 외피가 커집니다. **거절을 통과로 적지 않았습니다.** 지명 4행(154·155·335·334)은
④ 단계 자체가 인증서에서 FAIL이므로 독립 ④의 대상이 아니고(입력 `torsion{n}.json`이 없음), 153은 jet이
없어 두 검증기 모두 대상이 아닙니다. 상세는 `batch_results/INDEPENDENT_CHECK.json`과
`batch_results/independent/`.

### 6.8 10차 신규 인증 8행의 독립 검증 (2026-12-16)

무수정 `astra_delivery/HHT6/verify_twist.py`(④)를 10차 인증 8행 전부에 돌렸습니다. **7행 32/32 PASS,
row 412는 30/32**입니다(각 행 det D 구간이 인증서와 겹침).

| row | ④ (verify_twist) | ① (독립 235비트 Krawczyk) | 사용한 사슬 허용치 | K 외피 / box |
|---|---|---|---|---|
| 312 | **PASS 32/32** (26 ms) | 거절 (Krawczyk) | 1e−27 | 2.17e+08 |
| 358 | **PASS 32/32** (23 ms) | 거절 (Krawczyk) | 1e−27 | 2.79e+10 |
| 403 | **PASS 32/32** (17 ms) | 미실행 (세션 예산) | — | — |
| 404 | **PASS 32/32** (20 ms) | 미실행 (세션 예산) | — | — |
| 411 | **PASS 32/32** (20 ms) | 미실행 (세션 예산) | — | — |
| 412 | **FAIL 30/32** | 미실행 (세션 예산) | — | — |
| 413 | **PASS 32/32** (20 ms) | 미실행 (세션 예산) | — | — |
| 414 | **PASS 32/32** (21 ms) | 거절 (Krawczyk) | 1e−27 | 9.71e+08 |

**row 412의 ④ 미확정 — 원인을 측정한 그대로.** 떨어진 검사는 `delivered s fully contained`와
`delivered alpha fully contained` 둘입니다. 검증기 자신이 계산한 s·α 구간의 폭은 1.5e−18이고 그 중심은
인증서 값과 16자리까지 같습니다(0.8699720399915715 / 1.9630886223915163). 그런데 그 구간이 전달된 값을
포함하지 못합니다(차이는 1e−18 수준, 즉 구간 폭 한 개). **짝 행 411은 같은 스펙트럼의 전달 데이터로 32/32
통과**하며, 411의 검증기 구간 폭은 8.8e−19입니다. 두 행의 차이는 이 포함 검사가 경계에서 어느 쪽으로
떨어졌는가뿐이고, D 성분·det D·Krein 부호 검사는 412에서도 전부 통과합니다. 집계는 **“58/60 통과, row 10과
412 미확정”** 으로 적고, 412를 통과로 세지 않았습니다(§9). 인증서 자체의 ②판정과 독립 검증의 이 미확정은
별개입니다 — 412의 s₁·s₂는 Arb 인증서에서 여유 있게 타원입니다.

**①의 진행 상태를 그대로 적습니다.** 10차 8행 중 **3행만 기록된 거절**입니다(위 표). 235비트 사슬은 검증기
기본 허용치 1e−29에서 17,000스텝을 누적하면 닫히지 않으므로, 9차 10행이 실제로 닫혔던 **1e−27을 시드로**
놓고 다시 돌렸습니다. 세 행 모두 그 상태에서 사슬이 닫히고 Krawczyk가 거절했습니다(비율 2.17e+08~2.79e+10).
나머지 5행(403·404·411·412·413)은 **생성이 세션 예산 안에 끝나지 않아 미실행**입니다 — 17,000~19,500스텝의
235비트 생성을 한 번에 ~180초 쓰고, 그 뒤 Krawczyk 단계가 붙습니다. 행별 체크포인트
(`work/rowNNN/indep_steps.*.json`)는 남아 있어 다음 호출에서 이어집니다. **미실행을 통과로도 거절로도
세지 않았습니다.** 인증서 자체의 Krawczyk 비율은 같은 1e−35 상자에서 2.1e−08~2.6e−07입니다(§5.10 표).

---

### 6.9 11차 신규 인증 8행의 독립 검증 (2026-12-16 15:50~20:20)

무수정 `astra_delivery/HHT6/verify_twist.py`(④)를 11차 인증 8행 전부에 돌렸고, **8행 전부 32/32 PASS**입니다
(각 행 det D 구간이 인증서와 겹침, 행당 17~21 ms).

| row | ④ (verify_twist) | ① (독립 235비트 Krawczyk) | 사용한 사슬 허용치 | K 외피 / box |
|---|---|---|---|---|
| 7 | **PASS 32/32** (19 ms) | **PASS** (교차 42, 2,247스텝, 157초, 기본 허용치) | 기본(1e−29) | — (통과) |
| 349 | **PASS 32/32** (17 ms) | 거절 (Krawczyk) | 1e−23 | 6.74e+08 |
| 348 | **PASS 32/32** (17 ms) | 미실행 (세션 예산) | — | — |
| 324 | **PASS 32/32** (18 ms) | 거절 (Krawczyk) | 1e−23 | 2.73e+10 |
| 426 | **PASS 32/32** (21 ms) | 미실행 (세션 예산) | — | — |
| 510 | **PASS 32/32** | 미실행 (세션 예산) | — | — |
| 508 | **PASS 32/32** | 미실행 (세션 예산) | — | — |
| 507 | **PASS 32/32** | 미실행 (세션 예산) | — | — |

**①은 처음으로 4번째 통과 행을 냈습니다(row 7).** 2,247스텝짜리 사슬이라 235비트 고정소수점에서도 기본
허용치 1e−29로 사슬이 닫혔습니다(157초, 단일 워커, 교차 42 일치, 축소 주기가 주장 안에 있음). 지금까지 ①을
통과한 행은 1·6·11뿐이었고 모두 311~2,737스텝의 짧은 행입니다.

**324·349의 거절은 검증기 쪽 한계임을 수치로 다시 확인했습니다.** 두 행 모두 기본 허용치에서 사슬이 닫히지
않습니다(324: 스텝 8,374에서 편차 1.025e−29, 349: 스텝 12,534에서 1.013e−29). 허용치를 측정값보다 한 자릿수
위로 올리는 사다리(§8.4)를 그대로 밟아 324는 1e−26에서 스텝 16,448에 1.003e−26으로 다시 멈췄고, **1e−23에서야
사슬이 닫혔습니다**. 그 폭에서는 검증기 자신의 Krawczyk 외피가 고정 box(1e−35)의 **2.73e+10배**입니다
(349는 6.74e+08배). 같은 궤도의 프로듀서 인증서 Krawczyk 비율은 1e−35 상자에서 1.15e−06·3.16e−07이므로,
이 거절은 **궤도의 성질이 아니라 235비트 고정소수점 사슬의 누적 격자오차**입니다 — §8.4가 예고한 그대로이고,
17,000~18,500스텝 규모에서 처음 수치로 닫았습니다.

**미실행 5행(348·426·510·508·507).** 18,000~21,900스텝의 생성을 세션 예산(약 4분 × 슬라이스) 안에 끝내지
못했습니다. 4워커로 돌리면 46스텝/초(1,000스텝당 약 22초)이므로 행당 6~8분이 필요하고, 이번 세션에서는
독립 ④·문서·푸시에 시간을 배분했습니다. 행별 생성 체크포인트(`work/rowNNN/indep_steps.nNNN.*.json`)는
**보존했으므로 다음 호출에서 4워커로 이어집니다.** 미실행을 통과로도 거절로도 세지 않았습니다
(`INDEPENDENT_CHECK.json`의 `stage1_unrun`, 10차의 5행 403·404·411·412·413도 같은 표기로 소급 기록).

---

### 6.10 12차 신규 인증 5행과 11차 미실행 5행의 독립 검증 (2026-12-17 00:53~01:44)

**④ — 신규 인증 5행 전부 32/32 PASS.** 무수정 `astra_delivery/HHT6/verify_twist.py`를 642·643·444·590·591에
돌렸고, 행당 13~37 ms에 32개 검사 전부 통과했습니다(`batch_results/independent/twist_independentNNN.json`).
누적 ④는 **73궤도 중 71 통과·2 미확정**(row 10, row 412)입니다.

**① — 10행 생성 완료, 10행 전부 거절(측정치 그대로).** 11차가 `stage1_unrun`으로 남긴 5행과 12차 인증 5행을
4워커로 생성했습니다(18,491~24,214스텝, 생성 체크포인트 1,000스텝 단위·행당 4~6분). 인증서와 마찬가지로
**미실행을 통과로도 거절로도 세지 않았고**, 아래는 검증기가 인쇄한 값입니다.

| row | ④ | ① 1e−29 사슬 | 사다리 재시도(측정된 것만) |
|---|---|---|---|
| 348 | PASS 32/32 | 거절 — 8,415스텝, 1.0667e−29 | 1e−26: 16,824스텝, 1.0335e−26 / 1e−23: 닫힘, **K/box 5.39e+08** |
| 426 | PASS 32/32 | 거절 — 16,425스텝, 1.0850e−29 | 1e−26: 닫힘, **K/box 1.81e+08** |
| 510 | PASS 32/32 | 거절 — 14,756스텝, 1.0054e−29 | 1e−26: 18,841스텝, 1.0047e−26 / 1e−23: 닫힘, **K/box 2.50e+08** |
| 508 | PASS 32/32 | 거절 — 12,998스텝, 1.0242e−29 | 1e−26: 닫힘, **K/box 6.91e+07** |
| 507 | PASS 32/32 | 거절 — 8,442스텝, 1.0567e−29 | 1e−26: 16,527스텝, 1.0315e−26 (1e−23 미도달) |
| 642 | PASS 32/32 (37 ms) | 거절 — 8,643스텝, 1.0318e−29 | — |
| 643 | PASS 32/32 (17 ms) | 거절 — 12,535스텝, 1.0402e−29 | — |
| 444 | PASS 32/32 (15 ms) | 거절 — 8,822스텝, 1.0630e−29 | — |
| 590 | PASS 32/32 (19 ms) | 거절 — 16,519스텝, 1.0438e−29 | — |
| 591 | PASS 32/32 (13 ms) | 거절 — 10,143스텝, 1.0290e−29 | — |

**읽는 법.** 열 행 모두 편차가 허용치를 **0.3~8.5% 넘은 지점**에서 사슬이 끊깁니다(8,415~16,519스텝). 즉 원인은 궤도가 아니라
235비트 고정소수점 사슬의 누적 격자오차이고, 허용치를 올려 사슬을 닫으면 검증기 자신의 Krawczyk 외피가
box의 1e8~1e9배가 되어 거절됩니다(324의 2.7e10과 같은 계열). 이 배치로 “장행은 ①에서 거절된다”는 패턴이
**5행 더**(합계 64거절) 확정됐고, ①이 실제로 닫히는 행은 여전히 **311~2,247스텝의 짧은 행 넷**(1·6·7·11)입니다.
사다리는 더 넓은 허용치가 필요할 때만 밟았으므로, 642·643·444·590·591은 1e−29 측정만 있고 그것이
그대로 기록입니다. 403·404·411·412·413 다섯 행은 여전히 **미실행**(`stage1_unrun`)입니다.

---

### 6.11 13차 신규 인증 5행과 12차 미실행 5행의 독립 검증 (2026-12-17 06:31~11:26)

13차 세션은 ①부터 시작했습니다. 10차가 `stage1_unrun`으로 남긴 **403·404·411·412·413**을 4워커로 생성해
(행당 18,329~19,494스텝, 4분 30초~7분) 전부 **1e−29 사슬 허용치에서 거절**로 기록했고, 이로써 미실행 행은
**0**이 되었습니다. 거절 지점은 스텝 8,424(403)·12,998(404)·10,121(411)·16,416(412)·14,577(413), 편차
1.0059e−29~1.0668e−29로 12차의 5행(1.005e−29~1.085e−29)과 같은 **235비트 고정소수점 누적오차**입니다.

이어서 13차 신규 인증 5행(545·688·689·728·729)을 같은 방식으로 생성해(22,886~24,312스텝, 7~8분)
전부 거절로 기록했습니다: 스텝 14,898(1.0215e−29)·9,003(1.0130e−29)·12,805(1.0512e−29)·11,905(1.0137e−29)·
11,906(1.0260e−29). 사다리 재시도는 하지 않았습니다(12차에서 1e−26·1e−23으로 올려도 Krawczyk 외피가
box의 1e8~1e9배가 되는 것을 확인했으므로, 새 행은 거절로만 적습니다).

④는 신규 인증 5행 모두 `astra_delivery/HHT6/verify_twist.py`를 무수정으로 돌려 **32/32 PASS**를 받았습니다
(행당 17~37 ms, `det D` 구간 겹침·전달된 s와 α 포함·Krein 부호 일치·D 성분 겹침 포함). 결과는
`INDEPENDENT_CHECK.json`에 반영했습니다.

**누적(2026-12-17 11:26): ④ 76/78(미확정 row 10·412), ① 4/78(1·6·7·11), ① 거절 74, 미실행 0.**

### 6.12 14차 신규 인증 7행의 독립 검증 (2026-12-17 16:00~)

**④ — 신규 인증 7행 중 6행 32/32 PASS, row 685는 30/32.** 무수정 `astra_delivery/HHT6/verify_twist.py`를
684·685·687·803·804·808·811에 돌렸고(행당 18~25 ms), 684·687·803·804·808·811이 32개 검사 전부 통과와
인증서 det D 구간 겹침을 받았습니다. **685는 "delivered s fully contained"와 "delivered alpha fully contained"
두 검사가 떨어졌습니다** — 684와 685는 축척 사본이라 s·α가 16자리까지 같은데(684: s [−0.21244296037641067,
1.0671041274731953]), 685의 검증기 자신의 구간(폭 4.0e−18·3.8e−17)이 전달값을 경계에서 한 끼 못 담았습니다.
같은 입력으로 684는 통과합니다(구간 폭 4.1e−18·3.8e−17). D 성분·det D·Krein 부호·참조 해시 검사는 685에서도
전부 통과했으므로 **10차 row 412와 같은 검증기 경계 사례**로 기록하고, 통과로 세지 않았습니다.

**① — 신규 7행 전부 1e−29 사슬 거절.** `batch/independent_batch.py`를 4워커로 687·811·684·685·803·804·808에
돌려(행당 23,824~26,711스텝, 생성 4~8분) 전부 `stage1_unrun` 없이 거절로 기록했습니다. 거절 지점은 스텝
8,473~14,636, 편차 1.0022e−29~1.0457e−29로 12·13차의 거절(1.005e−29~1.085e−29)과 같은 **235비트 고정소수점
누적 격자오차**입니다(사다리 재시도는 하지 않았습니다 — 12차에서 1e−26·1e−23으로 올려도 Krawczyk 외피가
box의 1e8~1e9배가 되는 것을 확인). 측정 문자열은 `INDEPENDENT_CHECK.json`의 각 행 `stage1.measured`에
검증기가 인쇄한 그대로 있습니다.

| row | ④ (verify_twist) | ① (독립 235비트 1e−29 사슬) |
|---|---|---|
| 687 | **PASS 32/32** (25 ms) | 거절 — 스텝 11,998, 1.0452e−29 |
| 811 | **PASS 32/32** (21 ms) | 거절 — 스텝 14,636, 1.0055e−29 |
| 684 | **PASS 32/32** (22 ms) | 거절 — 스텝 12,660, 1.0058e−29 |
| 685 | **FAIL 30/32** — s·α 포함 2검사만 실패 | 거절 — 스텝 12,187, 1.0436e−29 |
| 803 | **PASS 32/32** (18 ms) | 거절 — 스텝 8,473, 1.0022e−29 |
| 804 | **PASS 32/32** (22 ms) | 거절 — 스텝 9,322, 1.0457e−29 |
| 808 | **PASS 32/32** (22 ms) | 거절 — 스텝 12,954, 1.0071e−29 |

**누적(2026-12-17): ④ 82/85(미확정 row 10·412·685), ① 4/85(1·6·7·11), ① 거절 81, 미실행 0.**

### 6.13 15차 신규 인증 6행의 독립 검증 (2026-12-17 21:42~22:07)

**④ — 신규 인증 6행 전부 32/32 PASS.** 무수정 `astra_delivery/HHT6/verify_twist.py`를 802·864·865·958·686·698에
돌렸고(행당 14~25 ms), 여섯 행 모두 32개 검사 전부 통과와 인증서 det D 구간 겹침을 받았습니다. 14차의 685처럼
s·α 포함 검사가 경계에서 떨어진 행은 이번에 없습니다.

**① — 신규 6행 전부 1e−29 사슬 거절.** `batch/independent_batch.py`를 4워커로 돌려(행당 26,000~28,000스텝,
생성 4~5분) 전부 `stage1_unrun` 없이 거절로 기록했습니다. 14차와 같은 **235비트 고정소수점 누적 격자오차**이며
사다리 재시도는 하지 않았습니다(12차에서 1e−26·1e−23으로 올려도 Krawczyk 외피가 box의 1e8~1e9배가 되는 것을
확인). 측정 문자열은 `INDEPENDENT_CHECK.json`의 각 행 `stage1.measured`에 검증기가 인쇄한 그대로 있습니다.

| row | ④ (verify_twist) | ① (독립 235비트 1e−29 사슬) |
|---|---|---|
| 802 | **PASS 32/32** | 거절 — 스텝 9,307, 1.0169e−29 |
| 864 | **PASS 32/32** | 거절 — 스텝 12,456, 1.0499e−29 |
| 865 | **PASS 32/32** | 거절 — 스텝 12,462, 1.0365e−29 |
| 958 | **PASS 32/32** | 거절 — 스텝 10,933, 1.0203e−29 |
| 686 | **PASS 32/32** | 거절 — 스텝 8,771, 1.0208e−29 |
| 698 | **PASS 32/32** | 거절 — 스텝 12,564, 1.0266e−29 |

**누적(2026-12-17 22:07): ④ 88/91(미확정 row 10·412·685), ① 4/91(1·6·7·11), ① 거절 87, 미실행 0.**
802의 `measured`에는 같은 거절이 두 번 적혀 있습니다 — 호출이 한 번 끊긴 뒤 같은 사슬을 처음부터 다시 생성해
같은 지점에서 같은 편차로 멈췄기 때문이고, 두 번째 값도 그대로 남겼습니다.

### 6.14 16차 신규 인증 7행의 독립 검증 (2026-12-18 02:18~03:23)

| row | ④ (`verify_twist.py` 무수정) | ① (235 bit) 거절 지점 | 프로듀서 K/r |
|---|---|---|---|
| 723 | PASS 32/32 | step 13,146 · 1.0200e−29 | 3.15e−07 |
| 724 | PASS 32/32 | step 14,751 · 1.0466e−29 | 9.87e−07 |
| 955 | PASS 32/32 | step 9,652 · 1.0076e−29 | 4.12e−07 |
| 862 | PASS 32/32 | step 8,349 · 1.0774e−29 | 3.19e−08 |
| 863 | PASS 32/32 | step 8,347 · 1.0010e−29 | 3.33e−08 |
| 908 | PASS 32/32 | step 12,718 · 1.0228e−29 | 4.50e−07 |
| 909 | PASS 32/32 | step 10,488 · 1.0214e−29 | 4.90e−07 |

**④**는 일곱 행 전부 32/32로 닫혀 누적이 **95/98**(미확정 row 10·412·685)이 됐습니다. det D 교차 검사에서
908/909의 양수 외피도 그대로 재현됐습니다(참조 det D 3.55e8·3.54e8). **①**은 일곱 행 전부 1e−29 사슬에서
거절됐고, 거절 지점 8,347~14,751스텝은 배치 12~15의 8,424~16,416 범위 안입니다. 862/863(사본 쌍)이
8,349 대 8,347스텝으로 거의 같은 자리에서 끊긴 반면 908/909는 12,718 대 10,488로 갈렸습니다. 723은 생성이
15,000스텝을 넘긴 뒤 prove 단계에서 13,146스텝 링크에서 끊겼습니다 — 같은 사슬의 누적 반올림이 원인이며
**궤도에 대한 반증이 아닙니다**(프로듀서 인증서의 Krawczyk 비율은 3.2e−08~1.07e−06). 누적 ①은
**통과 4/98(1·6·7·11), 거절 94, 미실행 0**입니다.

### 6.15 17차 신규 인증 1행의 독립 검증 (2026-12-18 05:35 · 08:57~09:07)

| row | ④ (`verify_twist.py` 무수정) | ① (235 bit) 거절 지점 | 프로듀서 K/r |
|---|---|---|---|
| 954 | PASS 32/32 (36 ms) | step 16,426 · 1.0208e−29 | 4.53e−08 |

**④**는 954 한 행 32/32로 닫혀 누적이 **96/99**(미확정 row 10·412·685)가 됐습니다. det D 교차 검사에서
954의 음수 외피도 그대로 재현됐습니다(참조 det D −1.9462e8 ± 1.9e5). **①**은 1e−29 사슬에서 step
16,426에서 거절됐고, 이는 배치 12~16의 8,347~16,416스텝 범위의 끝단입니다 — 954의 계획이 28,303스텝으로
길어 누적 반올림이 더 쌓인 결과이며 **궤도에 대한 반증이 아닙니다**(프로듀서 인증서의 Krawczyk 비율
4.53e−08은 누적 인증 행 중 가장 좋은 축). ④ 정지 7행은 인증이 아니므로 독립 검증 대상이 아니고, 어느
집계에도 들어가지 않습니다. 누적 ①은 **통과 4/99(1·6·7·11), 거절 95, 미실행 0**입니다.

### 6.16 18차 신규 인증 7행의 독립 검증 (2026-12-18 12:48~13:44)

**④ — 신규 인증 7행 중 6행 32/32 PASS, row 644는 30/32.** 무수정
`astra_delivery/HHT6/verify_twist.py`를 935·836·701·644·645·482·483에 돌렸고(행당 18~55 ms), 935·836·701·
645·482·483이 32개 검사 전부 통과와 인증서 det D 구간 겹침을 받았습니다. 각 행의 독립 det D는
935 −5.803612e8±1.16e6, 836 +4.052807e8±4.9e6, 701 −6.762636e12±4.7e10, 645 −9.852479e8±6.0e5,
482 −1.905828e8±5.0e4, 483 −1.860798e8±4.9e5로 모두 인증서 구간 안에 들어갑니다.

**644의 두 검사 — 원인을 수치로 적습니다.** 떨어진 것은 14차 685·10차 412와 같은
**`delivered s fully contained`·`delivered alpha fully contained`** 두 개입니다. 검증기 자신의 s₁ 구간 폭은
1.4e−17로, 644의 전달된 s₁ 구간(폭 1.14e−17)을 위 끝에서 **4.0e−20** 모자라게 담았고(상대 2.2e−20),
alpha₁은 아래 끝에서 **8.6e−21** 모자랍니다. 같은 궤도의 사본 **645는 같은 두 검사를 통과**합니다 — 검증기
자신의 s₁ 구간 폭이 4.4e−16으로 30배 넓기 때문입니다(전달값 중심은 두 행이 16자리까지 같습니다).
644의 D 성분·det D·Krein 부호·참조 해시 검사는 전부 통과했습니다. **통과로 세지 않았습니다.**
누적 ④는 **102/106 통과, 미확정 4**(row 10·412·685·644)입니다.

**① — 신규 7행 전부 1e−29 사슬 거절, 미실행 0.** `batch/independent_batch.py`를 4워커로 돌려(행당
20,298~28,447스텝, 생성 2~7분, 1,000스텝 체크포인트 재개) 일곱 행 모두 사슬 허용치 1e−29에서 거절됐습니다.
사다리 재시도는 하지 않았습니다(12차에서 1e−26·1e−23으로 올려도 검증기 자신의 Krawczyk 외피가 box의
1e8~1e9배가 되는 것을 확인). 측정 문자열은 `INDEPENDENT_CHECK.json`의 각 행 `stage1.measured`에
검증기가 인쇄한 그대로 있습니다.

| row | ④ (`verify_twist.py` 무수정) | ① (독립 235비트 1e−29 사슬) | 프로듀서 K/r |
|---|---|---|---|
| 935 | **PASS 32/32** (55 ms) | 거절 — step 12,445, 1.0172e−29 | 7.05e−08 |
| 836 | **PASS 32/32** (18 ms) | 거절 — step 15,722, 1.0069e−29 | 1.25e−07 |
| 701 | **PASS 32/32** (19 ms) | 거절 — step 8,369, 1.0306e−29 | 3.23e−07 |
| 644 | **FAIL 30/32** — s·α 포함 2검사만 실패(4.0e−20·8.6e−21) | 거절 — step 10,426, 1.0087e−29 | 1.92e−07 |
| 645 | **PASS 32/32** (20 ms) | 거절 — step 14,145, 1.0075e−29 | 3.32e−08 |
| 482 | **PASS 32/32** (19 ms) | 거절 — step 16,414, 1.0211e−29 | 2.05e−07 |
| 483 | **PASS 32/32** (19 ms) | 거절 — step 16,405, 1.0420e−29 | 1.36e−06 |

**누적(2026-12-18 13:44): ④ 102/106(미확정 row 10·412·685·644), ① 4/106(1·6·7·11), ① 거절 102, 미실행 0.**

### 6.17 19차 신규 인증 4행의 독립 검증 (2026-12-18 16:14~16:48)

**④ — 신규 인증 4행 전부 32/32 PASS.** 무수정 `astra_delivery/HHT6/verify_twist.py`를 929·940·705·706에
돌렸고(행당 18~59 ms), 넷 다 32개 검사 전부 통과와 인증서 det D 구간 겹침을 받았습니다. 각 행의 독립 det D는
929 −7.672452e8±1.32e7, 940 −8.347702e7±1.71e6, 705 −1.381663e9±2.68e6, 706 −9.143225e8±5.99e6로 모두
인증서 구간 안에 들어갑니다. 누적 ④는 **106/110 통과, 미확정 4**(row 10·412·685·644)입니다. 249·250은
인증서에서 ④ FAIL이므로 독립 ④ 대상이 아닙니다(18차 702와 같은 처리).

**① — 신규 4행 전부 1e−29 사슬 거절, 미실행 0.** `batch/independent_batch.py`를 4워커로 돌려(행당
24,218~27,578스텝, 1,000스텝 체크포인트 재개) 네 행 모두 사슬 허용치 1e−29에서 거절됐습니다. 사다리 재시도는
하지 않았습니다(12차에서 올려도 검증기 자신의 Krawczyk 외피가 box의 1e8~1e9배가 되는 것을 확인). 측정
문자열은 `INDEPENDENT_CHECK.json`의 각 행 `stage1.measured`에 검증기가 인쇄한 그대로 있습니다.

| row | ④ (`verify_twist.py` 무수정) | ① (독립 235비트 1e−29 사슬) | 프로듀서 K/r |
|---|---|---|---|
| 929 | **PASS 32/32** (59 ms) | 거절 — step 8,836, 1.0241e−29 | 8.77e−07 |
| 940 | **PASS 32/32** (18 ms) | 거절 — step 10,110, 1.0260e−29 | 1.09e−07 |
| 705 | **PASS 32/32** (18 ms) | 거절 — step 10,447, 1.0170e−29 | 9.69e−07 |
| 706 | **PASS 32/32** (19 ms) | 거절 — step 11,689, 1.0055e−29 | 2.82e−05 |

**누적(2026-12-18 16:48): ④ 106/110(미확정 row 10·412·685·644), ① 4/110(1·6·7·11), ① 거절 106, 미실행 0.**

### 6.18 전체 110행 독립 ① 재검증 — v2 검증기 (2026-12-18 16:56 ~ 12-19 05:40)

**결과: 110/110 통과, 거절 0, 미실행 0.** 전달된 1e−35 Krawczyk 상자와 1e−29 사슬 허용치를 그대로 쓰고
검사도 하나도 완화하지 않았습니다(110행 모두 `box_radius_multiplier` 1·`chain_tolerance` 1e−29·
`tangent_degree` 45). 결과 파일은 `batch_results/independent/independentNNN.json` 110개이며 모든 행의
`verifier_version`은 `v2-2026-12-18 (tube-free variational polynomial, tangent degree 45, re-centred frame chain)`입니다.

**무엇을 고쳤나 (v2-2026-12-18).** 이전 v1 검증기는 110행 중 106행을 거절했는데, 원인은 궤도가 아니라 검증기
산술이었습니다(§6.1의 기록). ⑴ 변분방정식 `Y' = A(z) Y`를 Gronwall 시험관(tube 1e−21)으로 부푼 Jacobian
`A = h Df(P(z)+δ)`로 풀어, 한 스텝마다 시험관 반경이 오차로 실려 `derr ~ 2.5e−20`에서 시작했습니다(수천~2.8만
스텝 사슬에서 외피 1e−24~1e−22 → Krawczyk 외피가 1e−35 상자의 1e8~1e11배). ⑵ 변분 Taylor 차수 D=27의 절단
잔차가 근접 조우 스텝에서 ~1e−34로 남았습니다. ⑶ 구간행렬 합성이 `|mid|·rad`로 넓어져 2.7만 스텝(row 929)에서
사슬 외피가 1e−29를 넘었습니다. v2는 검사를 그대로 두고 산술만 바꿨습니다: 변분방정식에 시험관 없는
**다항식 Jacobian** `A₀ = h Df(P(z))`(시험관은 Gronwall Lipschitz `gain`에만 사용), 변분 Taylor 차수
**D = ORDER−1 = 45**(절단 잔차 ~1e−51), 사슬을 **재중심 프레임** `x = mc + W·uc`(W는 정확한 이진 중점,
B=W⁻¹ Ball 가우스-조던, S ← S + B D (I+S); 상자 외피 `|W|·1e−35 ≈ 1e−30`, 점 외피 ~1e−46)으로 유지,
시험관·후보 Jacobian의 쌍대 평가를 한 번의 패스로 병합(비트 단위 동일 출력, 스텝당 약 16% 가속). 청크는 새 이름
`indep2_steps.*`로 써서 구 v1 조각을 재사용하지 않았습니다. 전달본 `astra_delivery/HHT6/independent.py`·
원본 엔진·`arxiv_paper/main.tex`(v1)는 무수정입니다.

**110행 전체 통계 (v2 결과 JSON에서 계산).**

| 항목 | 값 | 행 |
|---|---|---|
| 통과 | **110/110** (거절 0, 미실행 0) | — |
| 최대 contraction | **3.344e−24** | 358 (최소 2.656e−30, row 4) |
| 최대 peak deviation | **1.9076e−30** (1e−35 상자의 1.91e5배 이내) | 698 (최소 3.84e−33, row 1) |
| 최대 K_distance | **5.72e−44** | 4 (최소 3.25e−53, row 1) |
| 총 스텝 | **2,001,316** | 110행 합(행당 311~27,578) |
| 소요 시간 | 3개 세션 합산 약 **12시간 40분**(2026-12-18 16:56~22:59, 22:59~04:59, 04:57~05:40; 4 vCPU·4워커, 270초 슬라이스·1,000스텝 체크포인트 재개) | 행별 결과 JSON `seconds` 합은 마지막(완료) 호출만 세어 17,148.4초 = 4시간 45분 48초 |

**마지막 7행**(426(19,371) · 402(18,818) · 411(18,796) · 404(18,770) · 406(18,739) · 413(18,670) · 348(18,491),
합 131,655스텝)은 2026-12-19 04:57~05:40에 4워커·270초 슬라이스로 완주했습니다. 앞선 103행은 12-18 16:56~12-19 04:59의
두 세션에서 수행했습니다.

**갱신한 것.** `batch_results/independent/independentNNN.json` 110개(이전 4개 pass분 포함 v2 결과로 갱신),
`batch_results/INDEPENDENT_CHECK.json`(`summary`: orbits 110·stage1_pass 110·stage4_pass 106·both 106·
stage1_refused 0·stage1_unrun 0, `stage1_stats` 추가, v1 거절 설명을 v2 설명으로 교체), `batch_results/BATCH_SUMMARY.json`의
`independent` 블록, `README.md`, 이 문서. ④ 집계는 그대로 **106/110**(미확정 row 10·412·685·644)입니다.

---

---

## 7. 비용 (4 vCPU)

| 단계 | 실측 처리량 | 비고 |
|---|---|---|
| plan | 0.022 s/step (단일 코어) | 200 bit, N=30, hmax 0.075 |
| build | 0.092 s/step (워커 4) | 캐시 약 110 MB/궤도, 인증 후 삭제 |
| verify | 0.005 s/step (단일 코어) | |
| events + finish | 1.5 s + 0.4 s | 궤도 크기와 무관 |

| 배치 | 궤도 | 스텝 합 | 대략 소요(4 vCPU) |
|---|---|---|---|
| 1차 | 8 | 27,427 | 약 45분 |
| 2차 | 7 | 33,743 | 약 66분 |
| 2차 추가 | 2 | 18,081 | 약 35분 |
| 3차 | 9 | 139,311 | 약 4시간 40분 |
| 4차 | 5 (4 인증, 1 ① 실패) | 80,413 (927 포함) | 약 3시간 50분(2레인·레인당 워커 2, 06:30~10:28, 926 중도 중단 포함) |
| 5차 | 4 (4 인증) | 85,319 | 약 3시간 10분(2레인·레인당 워커 2, 10:48~13:57, 927 재계획·재빌드 포함) |
| 6차 | 6 (2 인증, 3 ④ 실패, 1 ① 실패) | 48,074 (313 포함) | 약 2시간 40분(2레인·레인당 워커 2, 15:40~18:20, 계획 포함) |
| 7차 | 4 (2 인증, 2 ④ 실패) | 54,313 (재계획 3회 + 32 캐시 재빌드 포함) | 약 5시간 50분(2레인·레인당 워커 2, 18:20~00:10, 독립 ④·① 포함) |
| 9차 | 15 (10 인증, 4 ④ 실패, 1 ① 실패) | 181,980 (153 재계획분 포함) | 약 4시간 40분(4레인·레인당 워커 1, 05:20~10:00) + 독립 ④·① 약 1시간(09:28~10:30). 스텝당 원가는 8차와 같은 범위(§5.9) |
| 10차 | 10 (8 인증, 2 ④ 실패) | 177,505 | 약 4시간 20분(4레인·레인당 워커 1, 10:38~14:56, 계획·검증 포함) + 독립 ④ 약 2분(15:02~15:04) + 독립 ① 3행 약 25분(15:08~15:34). 스텝당 0.25~0.30초/레인(§5.10) |
| 14차 | 8 (7 인증, 1 ④ 실패) | 203,233 | 약 4시간 31분(4레인·레인당 워커 1, 11:29~16:00, 계획·검증 포함) + 독립 ④ 약 0.2초/행 + 독립 ① 7행(생성 포함). 750스텝/분(§5.14) |
| 15차 | 7 (6 인증, 1 ④ 실패, 723 계획만) | 186,731 | 약 5시간 10분(17:00~22:10; 전반 4레인×1워커 400~680스텝/분, 후반 1레인×4워커·2레인×2워커 1,300~1,540스텝/분) + 독립 ④ 6행 약 0.1초 + 독립 ① 6행(생성 포함 약 25분). 머신 부하에 따라 3배 변동(§5.15) |
| 16차 | 8 (7 인증, 1 ④ 정지) | 213,485 | 약 5시간 19분(22:11~03:30; 계획 7행 포함, 1레인×4워커, 680~1,320스텝/분) + 독립 ④ 7행 약 0.3초 + 독립 ① 7행 약 1시간(생성 포함). 호스트 부하로 3배 가까이 변동(§5.16) |
| 17차 | 8 (1 인증, 7 ④ 정지) | 265,454 | 약 5시간 28분(03:29~08:57; 계획 8행 포함, 1레인×4워커, 900~1,500스텝/분) + 독립 ④ 1행 36 ms + 독립 ① 1행 약 10분(생성 포함). 1순위 계획은 954 단독 후 879·664·665 병렬, 2순위 계획은 4행 병렬(§5.17) |
| 18차 | 8 (7 인증, 1 ④ 정지) | 193,271 | 약 3시간 29분(09:19~12:48; 계획 8행은 4행씩 병렬로 10분, 빌드는 1레인×4워커 980~1,120스텝/분) + 독립 ④ 7행 약 0.3초 + 독립 ① 7행 약 55분(생성 포함). 이 배치는 계획이 빌드의 1/20 비용임을 보여 줬습니다(§5.18) |
| 19차 | 6 (4 인증, 2 ④ 정지) | 134,654 | 약 2시간 24분(13:50~16:14; 계획 6행은 4+2행 병렬로 8분 27초, 빌드는 1레인×4워커 1,210~1,335스텝/분) + 독립 ④ 4행 약 0.1초 + 독립 ① 4행 약 34분(생성 포함). 이 배치로 110행 viable 후보 풀이 닫혔습니다(§5.19) |
| 12차 | 8 (5 인증, 3 ④ 실패) | 176,321 | 약 3시간 50분(4레인·레인당 워커 1, 21:16~01:06, 계획·검증 포함; 꼬리 590/591은 레인당 2워커) + 독립 ④ 약 1분 + 독립 ① 10행 약 1시간(생성 포함). 스텝당 767스텝/분(11차와 같음) |
| 11차 | 12 (8 인증, 4 ④ 실패) | 201,234 | 약 4시간 23분(4레인·레인당 워커 1, 15:26~19:49, 계획·검증 포함; 마지막 507 구간은 2워커) + 독립 ④ 약 1분 + 독립 ① 3행 약 16분(생성 포함). 스텝당 0.20~0.30초/레인(§5.11) |
| 독립 검증 ①·④ (30궤도) | 30 | 312,271 + 6차분 | 약 2시간 40분 (2026-12-15 13:57~15:04) + 6차분 약 25분(4·196, stage ① 196은 235 bit 체인 1e-28까지) |
| 독립 ① 재검증 v2 (110궤도) | 110 | 2,001,316 | 약 12시간 40분(4 vCPU·4워커, 2026-12-18 16:56 ~ 12-19 05:40, 3세션; 270초 슬라이스·1,000스텝 체크포인트 재개, 행별 JSON `seconds` 합 4시간 45분 48초) |
| 전체 971행 float 1차 | 971 | **1.38e7** | **약 30분**(워커 4) |
| twist 지표(389행) | 389 | **2.92e6** | **약 60분**(워커 4) |

궤도 1개당 **스텝 × 0.12 s**가 실질 비용입니다(T가 길고 조우가 많은 궤도일수록 비쌉니다).
971행 전체를 4단계로 인증하려면 **수십~백여 시간**(4 vCPU) 규모입니다.

---

## 8. 다음 단계 — 후보 풀이 닫힌 뒤 남은 일

19차가 110행 viable 후보 풀의 마지막 6행을 판정해 **풀이 닫혔습니다**(인증 90 · ④ 정지 20). 다음 배치를
"후보를 골라 돌리는" 방식으로 잇는 것은 더 이상 불가능합니다. 남은 일은 다음 넷입니다.

1. **④ 자체를 넓히는 것이 인증을 늘리는 유일한 길입니다.** ④ 정지 41행 중 상당수(879·664·665·249·250 등)는
   스펙트럼이 멀쩡하고 ①②③을 통과했으며 jet 봉인 폭만 큽니다. 17차 §8-3과 18차 §5.18의 권고가 그대로
   유효합니다 — (가) `finish`의 3차 jet 봉인 정밀도를 올려 다시 봉인하고 det D를 다시 재는 것, (나) 섹션
   선택을 바꿔 더 나은 조건수의 반환 사상을 쓰는 것. 19차의 249/250은 ③ 간격 7.90e−4·jet 1e−6대에서도
   외피가 1e14~1e15로 벌어졌으므로, near-resonant 행은 (나) 쪽이 더 유망합니다.
2. ~~**①의 재설계가 여전히 가장 급합니다.**~~ → **2026-12-19 완료(§6.18).** v2-2026-12-18 검증기(관 미포함
   변분 다항식 D=45, 재중심 프레임 사슬, 쌍대 평가 병합)로 110행 전부가 전달된 1e−35 상자·1e−29 사슬
   허용치를 바꾸지 않고 통과했습니다(거절 0, 미실행 0, 2,001,316스텝). 남은 독립 검증의 빈칸은 ②·③ 재구현과
   독립 ④ 미확정 4건입니다.
3. **독립 ④ 미확정 4건.** row 10·412·685·644입니다. 다음 확인은 411/412, 684/685, 644/645 세 쌍의
   `jet`·`torsion` 입력을 항목별로 바꿔 어느 입력이 포함 검사를 뒤집는지 재는 것입니다.
4. **사본 쌍 통제 실험의 누적.** 19차는 705/706(jet 3.2배·외피 상대 폭 3.4배 → 둘 다 인증)과
   249/250(jet 7.3배·외피 폭 37배 → 둘 다 정지)을 더했습니다. 판정이 갈린 사례(323/324, 443/444, 958/959,
   686/687, 701/702)와 같은 방향의 데이터가 쌓였으니, jet 봉인 폭과 det D 외피 폭의 관계를 한 표로 모아
   미는 것이 다음 정리 작업입니다.

**④ 사전 기록 규칙은 그대로 — 문턱 없이 "0 포함만 실패 예정".** 19차 6/6(누적 41/41). 통과 상한 0.311(729),
19차 최대 통과 1.30e−02(940). **`batch/plan.py` 체크포인트는 원자적입니다**(17차).

---

## 9. 범위와 한계 (그대로 옮겨 적을 것)

- 이 결과는 **컴퓨터 보조 인증**이며 동료심사를 거치지 않았습니다.
- 신규 인증 궤도는 **세계 최초·유일 증명이 아닙니다.** 같은 방법으로 Nguyen이 row 4·88을 이미 닫았고,
  우리는 Arb 경로로 같은 종류의 계산을 다른 궤도에 적용했을 뿐입니다. 6차에서 인증한 **row 4는 그 출판된
  Moth II 증명의 재현**이고(우리 det D 구간 [−87960, −84513] ⊂ 그의 [−89587, −82887]), 새 결과로 세지 않습니다.
  문헌 밖 인증 궤도는 **107행(고유 66궤도)**이고, row 196은 195의 축척 사본, 352·71은 각각 353·72의 사본,
  405/406·350/351·401/402, 9차의 67/68·123/124·125/126·193/194·199/200, 10차의 312/313·358/359·403/404·411/412·413/414, 11차의 7/6(앞선 release)·510/511, 12차의 642/643·590/591은 서로의 사본, 13차의 688/689·728/729도 서로의 사본입니다
  (348/349는 사본 쌍이지만 323이 ④에서 멈춰 324는 단독, 13차의 544/545도 544가 ④에서 멈춰 545는 단독으로 셉니다. 17차의 954는 16차 955의 사본이고 둘 다 인증되어 한 궤도로 합쳐지며, 664/665와 904/905는 둘 다 ④에서 멈춰 인증 집계에 들어가지 않습니다).
- **Lyapunov 안정성 주장이 아닙니다.** KAM 안정성(양의 측도 불변 토러스 존재)입니다.
- 인증서의 모든 수치는 Arb 구간이며, ①②③④ 각각의 게이트를 통과한 것만 PASS로 표시했습니다.
- **18차의 ④ 정지 1행(702)은 궤도의 불안정이 아니라 jet 봉인 폭입니다.** 702는 인증된 701의 축척 사본으로
  s₁·s₂·③ 간격이 10자리까지 같고 ①②③을 똑같이 통과했지만, 3차 jet 중앙 상대반폭이 4.5e−8 대 9.9e−7로
  22배 벌어져 det D가 ±4.32e12로 0을 안았습니다. 같은 배치의 644/645·482/483은 jet 폭이 11~19배 차이인데도
  **둘 다** 인증됐으므로, "같은 궤도면 같은 판정"은 ④에 대해 성립하지 않고 **jet 폭이 판정을 가르는 문턱은
  아직 좁혀지지 않았습니다**(§5.18).
- **19차의 ④ 정지 2행(249·250)은 궤도의 불안정이 아니라 det D 외피가 0을 걸친 기록입니다.** 두 행은 사본 쌍으로
  s₁·s₂·③ 간격이 16자리까지 같고 ①②③을 통과했으며(③ 최소 각 간격 7.90e−4), ④에서 det D가
  [−1.98e14, +1.94e14]·[−7.26e15, +7.26e15]로 0을 안았습니다. 이 배치로 110행 viable 후보 풀은 **판정 완료로
  닫혔습니다**(인증 90 · ④ 정지 20, §5.19).

  시간 꼬리는 `tm_cauchy`의 해석적 부등식으로 검증했습니다(외삽 아님).
- **스크리닝은 float64**입니다. 판정용이 아니라 순위·위험 표시용이며, s는 약 1e−8, 간극은 1e−8 이하가
  잡음 바닥입니다. twist 지표는 ρ ≥ 0.01인 389행에만 있습니다.
- 캐시(`cache*.jsonl`, 약 110 MB/궤도)는 신뢰하지 않는 중간 산물이며, 검증 후 삭제했습니다
  (실패 행도 jet이 남아 있어 재빌드 가능).
- **독립 검증은 ①·④만 다시 계산합니다.** ②(선형안정)·③(비공명)은 독립 재구현이 없고 인증서 값만 있습니다.
- **독립 ①은 v2 검증기(2026-12-18)로 110개 전부를 통과**했습니다(거절 0·미실행 0, 2,001,316스텝, 전달된 1e−35 상자·1e−29 사슬 허용치 그대로; §6.18, `INDEPENDENT_CHECK.json`의 `summary`·`stage1`·`stage1_stats`). 이전 v1 검증기의 거절 106건(§6.1·§6.5~§6.17)은 전달본 `independent.py` 산술(시험관으로 부푼 변분 Jacobian·D=27)의 한계를 기록한 것이고, v2 재검증으로 대체되었습니다. ②(선형안정)·③(비공명)은 여전히 독립 재구현이 없습니다.
- **7차의 ④ 실패(32·17)도 궤도의 불안정이 아니라 3차 jet의 상대 폭입니다.** 둘 다 ②③을 여유 있게 통과했고
  (스펙트럼 여유 0.044·0.0031), 실패 원인은 `jet{n}.json` 3차 항목의 중앙 상대 반폭 2.2e+8·5.5e+7입니다(det D 구간이 ±10³²~10³⁴로 대칭).
- **7차 실행 사고 2건을 그대로 남깁니다**: (가) row 32는 1e−29로 재계획하면서 **plan 파일 해시가 바뀌어 기존 캐시가
  `cache provenance`로 거절**됐고, 10,867스텝을 처음부터 재빌드했습니다(재계획→재빌드가 필요하다는 사실의 실증).
  (나) 한 번의 시스템 재시작으로 빌드가 중단됐고, 1,000스텝 체크포인트에서 재개했습니다(손실 없음).
- **7차 미실행분은 8차에서 전부 소진했습니다**: 후보 풀 10행(352·350/351·401/402·405/406·300·511·71)은 8차에서
  전부 4/4 인증됐고, row 21만 미완입니다(§5.8). row 21은 "미판정"이 아니라 **고정 샐 사슬로는 불가능하다고
  측정된 행**입니다(폭을 바꿔도 스텝 탐색 결과가 같은 것으로 확인).
- **8차는 fast_engine으로 돌렸습니다.** 원본 `astra_delivery/HHT6`은 무수정(`SHA256SUMS` 70항목 OK)이고,
  `batch/` 드라이버도 무수정입니다. 동치 근거는 `fast_engine/BENCHMARK.md`와 재실행한 `tests/test_equiv.py`
  (불일치 0)입니다. 다만 **8차의 인증서는 원본 엔진이 아니라 C 코어가 만든 산술로 계산됐다**는 사실을
  `producer_engine: "fast"`로 각 인증서에 남겼습니다.
- **9차는 후보 재선정 근거를 문서에 남깁니다.** 지명 후보 5행 중 4행(154·155·335·334)은 ①②③ 통과·④ 실패,
  153은 ① Krawczyk 거절이고, 이는 궤도의 불안정이 아니라 2번째 쌍의 근포물선성(분모) 때문입니다(§5.9·§4.2).
  실행하지 않은 8행(494·495·691·690·841·842·910·911)은 **판정하지 않은 행**으로 남기며 FAILED로 세지 않습니다.
- **10차 작성 중 발견한 사고 1건(그대로 남깁니다).** 10차 실행기가 슬라이스 예산을 넘길 때 `subprocess.run`의
  기본 처리는 자식만 죽이고 손자의 파이프가 닫히기를 기다리므로, 슬라이스마다 40~60초가 회수되지 않고
  버려졌습니다(전체의 약 20%). `start_new_session=True` + `killpg`로 바꾼 뒤 사라졌고, 이후 슬라이스는
  240초 예산에 15~25초 오버헤드로 끝났습니다. 이 기록은 배치 원가를 다시 읽을 때 필요합니다.
- **10차의 ④ 실패 2행은 궤도의 불안정이 아니라 3차 jet 폭입니다.** 151은 여유 8.7e−3·jet 1.6e−4,
  359는 여유 3.7e−3·jet 3.55e−7이고 둘 다 ①②③을 통과했습니다. 특히 359는 **358의 축척 사본**인데
  358은 인증되고 359는 ④에서 멈췄으므로, "같은 궤도면 같은 판정"이라는 문장은 ④에 대해 성립하지 않습니다(§5.10).
- **독립 ④의 미확정은 2건입니다(row 10, row 412).** 12차 기준 “71/73 통과 2개 미확정”으로 적어야 합니다.
  412는 전달된 s·α가 검증기 자신의 1.5e−18 폭 구간을 1e−16 안에서 벗어나 두 검사가 떨어졌고, 짝 411은 같은
  입력으로 32/32 통과합니다. 인증서 자체의 ②판정(타원 쌍)과는 별개입니다(§6.8).
- **9차 인증서도 `producer_engine: "fast"`**이고, 153만 계획 폭이 1e−28입니다(나머지 14행은 1e−29,
  재계획한 153의 사슬은 스텝 11,556개 중 0개가 이전 계획과 다름).
- **8차 10행은 모두 ④가 닫혔습니다**(스펙트럼 여유 0.071~0.235, 3차 jet 중앙 상대반폭 3.9e−10~3.6e−07).
  350/351·405/406은 det D가 양수이며, 새 궤도 계열은 5개입니다(§5.8). row 21을 제외하면 2018 매핑은
  10/11행 그대로이고, 마지막 1행은 다른 사슬 구조가 필요합니다.
- **6차의 ④ 실패는 궤도의 불안정이 아니라 3차 jet의 상대 폭입니다.** row 8·13·16은 ②③을 여유 있게 통과했고
  (s₂ 여유 5e−2~1.3e−1), 실패 원인은 `deg-3 jet` 계수의 중앙 상대 반폭 1e+4~1e+5입니다(det D 구간이 ±10¹⁹~10²⁷로 대칭).
  row 3은 여기에 근포물선(여유 1.2e−4)이 겹칩니다. 두 손잡이(사슬 폭 1e−30→1e−33은 스텝 3,386개를 하나도 바꾸지 않고,
  상자 반경 1e−42는 Krawczyk가 거절)로는 닫히지 않았고, **④ 미완은 "궤도가 twist 0"이라는 뜻이 아닙니다.**
- **row 32는 인증서가 있으나 FAILED입니다** — 6차의 실행 사고(캐시 폐기)는 7차에서 재빌드로 해결했고, ①②③을 통과하고 ④에서 멈췄습니다.
  **row 313은 7차에서 CERTIFIED**가 되었습니다. 7차의 32·17은 "미판정"이 아니라 **④ 미완으로 판정된 행**입니다.
- **독립 ④의 미확정은 2건**(row 10, row 412)입니다. 최신 집계는 “71/73 통과, 2개 미확정”이고, `INDEPENDENT_CHECK.json`의 `summary`(orbits 73·stage4_pass 71·stage1_pass 4·stage1_refused 64·stage1_unrun 5)와 §6 표가 같은 수를 씁니다.
  512 bit 재확인(§6.3)은 이 집계를 바꾸지 않았습니다. 5차 4행은 모두 32/32로 통과했지만, 927의 det D 상대 폭은 8.5%로
  인증서 자체가 가장 넓습니다(부호는 확정).
- **4차 배치는 5행만 돌렸습니다**(요청 범위 8~10행). 스텝당 원가를 실측(0.45 CPU·s/스텝)해 계산하면 6시간 창에
  들어가는 양이 7~9만 스텝이고, 상위 순위 행들이 비싸서(927 혼자 27,597스텝, 261·191·192가 13,300~15,500스텝)
  8행은 넘깁니다. 5차도 4행·85,319스텝이었습니다.
- **927은 4차 시점에 인증서가 없었습니다.** ①이 사슬 폭(1e−30) 때문에 거절됐고, 궤도의 안정성에 대한 진술이 아니라 계획 파라미터에
  대한 진술이었습니다. 5차에서 폭을 1e−29로 넓혀 ①②③④를 모두 닫았고, 그 인증서의 `chain_width`는 이 행만 1e−29입니다(다른 26행은 1e−30).
- 원본 엔진 `astra_delivery/HHT6`는 무수정이며, 작업 종료 시 `sha256sum -c SHA256SUMS` 전 항목 OK를
  재확인했습니다.
- `batch_results/work/` 는 재현용 작업 폴더이고, 배포용 산출물은 `batch_results/HHT_rowNNN.json`,
  `BATCH_SUMMARY.json`, `INDEPENDENT_CHECK.json`, `screening.json`, 이 문서입니다.

---

- **11차는 4단계 판정을 12행에 대해 끝냈고, ④의 예측 지표를 바꿨습니다.** 인증 8행(7·349·348·324·426·510·508·507)과
  ④ 정지 4행(54·91·323·321)의 구분은 스펙트럼 여유로도 deg-3 jet 폭으로도 서지 않고, **det D 구간의 상대 폭**
  (인증 4.4e−9~0.103 대 실패 18.8·2.5e7·정의 불가 2행)으로 섭니다. 이 값은 `finish` 뒤에만 알 수 있습니다(§5.11·§8.2).
- **11차의 ④ 실패는 궤도의 불안정 진술이 아닙니다.** 네 행 모두 ①②③을 통과했고(비공명 간격 3.4e−02~5.4e−02),
  det D 구간이 0을 걸친 것뿐입니다. 54·91은 `Intermediate_Moth`이고 ρ가 0.010~0.012로 문턱 바로 위입니다 —
  저 ρ가 원인이라는 것은 **가설**이며 측정으로 확정하지 않았습니다.
- **11차 실행기 변경 1건**: 레인이 자기 행을 끝낸 뒤 남은 행이 전부 다른 레인에 클레임되어 있으면 즉시 종료해
  vCPU 하나가 유휴가 되던 문제를, "미완료 행이 클레임 중이면 10초 대기 후 재시도"로 고쳤습니다(`work/drive11.py`).
  이 변경은 스케줄링에만 영향을 주고 산술에는 관여하지 않습니다.
- **11차도 `producer_engine: "fast"`** 입니다(전 행 사슬 폭 1e−29, `fast_engine/kam` C 코어). `batch/` 드라이버는
  무수정이고, 원본 `astra_delivery/HHT6`도 무수정(`SHA256SUMS` 70/70 OK)입니다.
- 11차 12행의 젯 캐시(행당 0.4~0.9 GB)는 인증 8행에 대해 `batch_prove.py`가 자동 삭제했고, ④ 실패 4행의 캐시는
  재검토용으로 남겨 두었다가 배치 종료 시 삭제했습니다(jet·torsion은 남아 있어 재빌드 없이 재검증 가능).
- **① 미실행 5행의 생성 체크포인트는 보존**했습니다(`work/rowNNN/indep_steps.nNNN.*.json`). 다음 호출에서
  4워커로 이어지며, 이 파일들은 저장소에 포함되지 않습니다(`.gitignore`).

---

- **12차의 ④ 정지 3행(441·442·443)은 궤도의 불안정 진술이 아닙니다.** 셋 다 ①②③을 통과했고(여유 0.221·0.221·0.0312,
  최소 각 간격 1.1e−03~1.3e−02), det D 구간이 0을 걸친 것뿐입니다. 441은 ±3.69e26, 442는 [−7.95e17, +7.20e17],
  443은 ±3.78e22로 **정확히 대칭에 가깝고**, 이 경우 상대 폭은 정의되지 않습니다(`detwidth.json`의
  `detD_relative_width: null`).
- **축척 사본이 ④에서 갈리는 세 번째 사례가 나왔습니다(443 정지·444 인증).** 443/444는 같은 궤도(ρ 0.3836, s₁·s₂가
  15자리까지 같음)인데 det D 외피가 ±3.78e22 대 [−2.97e11, −2.96e11]로 10^11배 다릅니다. 358/359, 323/324에 이어
  “같은 궤도면 같은 판정”이 ④에서는 성립하지 않는다는 것이 사본 3쌍에서 확인됐습니다.
- **486·487은 12차에 착수하지 않았습니다**(계획 단계도 들어가지 않음). 미판정이며 FAILED로 세지 않습니다. 13차 1순위입니다.
- **12차 실행기 변경 3건**은 모두 스케줄링·기록에만 관여하고 산술에 관여하지 않습니다: (가) `verify` 직후 `finish`를
  먼저 돌려 det D 상대 폭을 기록하고 `done()`을 정규형+`events` 둘 다로 바꾼 것, (나) 클레임을 pid의 `/proc` 시작
  시각까지 확인하도록 고친 것(pid 재사용으로 642·643이 6분간 건너뛰어진 실제 사고), (다) 캐시 줄 수를 마지막 샤드만
  세도록 바꾼 것(스테이지 결정마다 1.1 GB를 읽어 슬라이스당 35~60초를 잃던 비용). `batch/` 드라이버와
  `batch_prove.py`의 산술 경로는 그대로입니다.
- **12차 8행의 젯 캐시(행당 0.9~1.1 GB)** 중 인증 5행은 `batch_prove.py`가 자동 삭제했고, ④ 정지 3행은 재검토 후
  배치 종료 시 삭제했습니다. 590/591은 계획이 예상보다 길어(22,756·22,076스텝) 꼬리에서 레인당 2워커로 돌렸습니다.
- **① 12차 결과 10행 전부 거절**이며, 그중 348·510·507의 사다리는 1e−23까지 끝까지 밟지 못한 행이 있어 **측정된
  것만** `INDEPENDENT_CHECK.json`에 적었습니다(미측정을 추정으로 채우지 않았습니다).

---

---

- **14차의 ④ 정지 624는 궤도의 불안정 진술이 아닙니다.** ①②③을 통과했고(여유 0.0188, 최소 각 간격 1.56e−02,
  K/r 3.28e−03), det D 구간이 0을 걸친 것뿐입니다([−1.0694e19, +1.0694e19]). 3차 jet 중앙 상대반폭이 2.9e−04로
  인증 7행(7.0e−08~1.9e−05)보다 한 자릿수 이상 크고 (여유)/(jet) 비가 65로 인증 7행(3.3e+04~6.2e+06)과
  갈립니다 — 원인 분류용 관측이며 ④ 미완이 "twist 0"이라는 뜻은 아닙니다.
- **14차 실행기 변경 2건**은 스케줄링·기록에만 관여하고 산술에 관여하지 않습니다: (가) 클레임 생존 확인의
  `drive12.py` 문자열을 `drive14.py`로 고친 것, (나) 캐시 줄 수를 샤드별 실제 줄 수로 세고 파일 크기 키로
  캐시한 것(13차 688의 3분 재빌드 제거). `batch/` 드라이버와 `batch_prove.py`의 산술 경로는 그대로이고,
  `producer_engine: "fast"`·사슬 폭 1e−29입니다.
- **14차 8행의 젯 캐시(행당 0.9~1.1 GB)** 중 인증 7행은 `batch_prove.py`가 자동 삭제했고, ④ 정지 624는
  jet·torsion을 남긴 채 캐시만 삭제했습니다(`cache*.jsonl` 잔여 0개).
- **독립 ④의 미확정은 3건입니다(row 10, 412, 685).** 14차에 685가 더해졌고, 685는 짝 684가 같은 s·α로
  32/32 통과하는데 검증기 자신의 s·α 구간이 전달값을 경계에서 못 담아 두 검사가 떨어진 경우입니다(§6.12).
  인증서 자체의 ②판정(타원 쌍)과는 별개입니다.
- **14차 ①은 7행 전부 거절**입니다(1e−29 사슬의 235비트 고정소수점 누적오차). ① 통과는 여전히 4행(1·6·7·11)이고,
  거절 81·미실행 0입니다.

---

- **15차의 ④ 정지 959는 궤도의 불안정 진술이 아닙니다.** ①②③을 통과했고(여유 0.0650, 최소 각 간격 2.20e−02,
  K/r 2.19e−06), det D 구간이 0을 걸친 것뿐입니다([−2.825e8, +9.840e7], 상대 폭 4.14). 같은 s·α의 사본 958은
  인증됐습니다.
- **15차는 예정 8행 중 7행만 판정했습니다.** 723은 계획(26,475스텝)만 만들고 빌드·검증을 하지 않았으며,
  **미판정 행**으로 16차로 넘깁니다(FAILED로 세지 않음). 실행 중 20:46에 한 레인이 빈 젯 상태에서 `cert`를
  돌려 `HHT_row723.json` 스텁(verdict FAILED, failed_stage 1_existence)을 남겼으므로 **그 파일을 지웠습니다** —
  판정이 아니라 산물입니다.
- **15차 실행기·러너 추가분**은 스케줄링에만 관여합니다: `work/drive15.py`(drive14의 사본, 클레임 문자열만 변경),
  `run15.sh`·`run15b.sh`(4·2레인), `run15d.sh`(1레인 4워커), `run15e.sh`(3레인+독립①), `run15f.sh`(2레인×2워커),
  `indep15.py`(행별 `--budget` 슬라이스), `status15.py`, `twist15.py`, `stage1_record15.py`, `stage4_add_batch15.py`,
  `summary15.py`, `gather15.py`, `doc15.py`. `batch/` 드라이버와 `batch_prove.py`의 산술 경로는 그대로이고
  `producer_engine: "fast"`·사슬 폭 1e−29입니다.
- **15차 7행의 젯 캐시(행당 1.1~1.2 GB)는 전부 삭제**했습니다(인증 6행 + 정지 959). jet·torsion·events·
  detwidth는 남아 있어 재빌드 없이 재검증할 수 있고, `cache*.jsonl` 잔여는 0개입니다. 723은 캐시를 만들지
  않았습니다(계획만).
- **독립 ④의 미확정은 3건 그대로입니다(row 10, 412, 685).** 15차 신규 6행은 모두 32/32입니다.
- **15차 ①은 6행 전부 거절**입니다. ① 통과는 여전히 4행(1·6·7·11)이고, 거절 87·미실행 0입니다.
- **처리량 변동은 원인 미확정입니다.** 같은 4 vCPU·같은 산술에서 세션 전반 400~680스텝/분, 후반
  1,300~1,540스텝/분이 나왔습니다. 관측된 load average가 3.4에서 1.5로 내려간 것과 시간이 맞물리지만,
  인과를 측정으로 확정하지는 않았습니다(§5.15).

## 10. 파일 지도

```
three-body-kam/
  batch_prove.py                     배치 실행기 (행 → 4단계 → 인증서), --engine fast|orig 추가 (8차)
  fast_engine/                       8차부터 쓰는 초고속 엔진 (같은 FLINT 산술의 C 코어)
    BENCHMARK.md                     단계별·병목별 A/B 실측과 동치 검증 (1.82×)
    kam/_fast.c, kam/gen_series.inc  공간 제트·시간 재귀 C 구현, 빌드: kam/build_ext.py
    kam/, build.py, verify.py, ...   원본과 같은 CLI (캐시는 cacheN.bin)
    _baseline_ref/                   손대지 않은 원본 사본 (A/B 전용)
    tests/test_equiv.py              C 코어 ↔ 파이썬 참조 구현 원자 대조 (불일치 0)
  batch/
    screen_all.py                    전체 971행 float 스크리닝 (1차 ρ / 2차 twist 지표)
    merge_screening.py               두 단계 병합 → screening.json (후보 풀 판정)
    summarize.py                     인증서 → BATCH_SUMMARY.json (1~10차 행 표시)
    independent_batch.py             독립 ①: 전달본 independent.py에서 출발한 별도 구현 — v2-2026-12-18 (관 미포함 변분 다항식 D=45, 재중심 프레임 사슬, 쌍대 평가 병합)
    verify_independent_all.py        위 ①과 전달본 verify_twist.py(④)를 인증 궤도 전체에 돌리는 드라이버
    screen.py                        (1차) 55행 조사 기반 후보 표 — screen_all.py가 대체
                                     (출력은 screening_legacy55.json 으로 바꿔 둠)
    plan.py  build.py  verify.py  check_events.py  finish.py
                                     HHT6 드라이버의 일반화 복제본 (차이는 각 docstring)
  batch_results/
    HHT_row001…909.json              궤도별 인증서 129개 (인증 97 / 실패 32; release row 6은 별도)
    BATCH_SUMMARY.json               1~15차 통합 요약 + 독립 검증 요약 (기계 판독용)
    INDEPENDENT_CHECK.json           독립 ①·④ 결과 (110궤도: ① 110/110 통과, ④ 106/110, 허용치·stage1_stats + row 10의 512 bit 재확인)
    STAGE4_INDEX.json                ④ 경험 조건 지표 120행 (detD 상대 폭 열 포함)
    independent/                     독립 검증기 출력 증거 (independentNNN.json, twist_independentNNN.json,
                                     row10_twist_higher_bits.json, higher_bits_*.json)
    screening.json                   971행 스크리닝 표 + 후보 풀 + 상위 40행
    screen_all.jsonl                 1차 원자료 (971행)
    screen_all_twist.jsonl           2차 원자료 (389행)
    rows_rho_ge_0.01.txt             2차 스크리닝 대상 389행 목록 (재현용)
    work/rowNNN/                     재현용 작업 폴더 (plan·jet·torsion·events·로그; 캐시는 인증 후 삭제)
    work/drive8.py                  8차 레인 드라이버 (2레인, 큐·클레임, 폭 1e-29 고정)
    work/status8.py                  작업 폴더 한 줄 현황 (8차)
    work/drive10.py, run10.sh       10차 레인 드라이버(4레인, 프로세스 그룹 킬, 큐·클레임)
    work/status10.py, report10.py, gather10.py   10차 현황·보고 수치·집계
    work/twist10.py                  10차 행의 독립 ④를 INDEPENDENT_CHECK.json에 기록
    work/drive11.py, run11.sh, run11b.sh    11차 레인 드라이버(4레인, 큐가 비어도 클레임 대기)와 슬라이스 러너
    work/tail11.sh, b507.sh          11차 꼬리 구간(긴 행을 2~3워커로 먼저 돌리는 러너)
    work/diag21.py                  row 21 스텝 붕괴 진단 (폭 무관성 측정)
    work/stage4_add_batch8.py       STAGE4_INDEX.json에 8차 10행 추가 (313으로 공식 재검증)
    work/stage4_add_batch10.py      STAGE4_INDEX.json에 10차 10행 추가
    work/stage4_add_batch11.py      STAGE4_INDEX.json에 11차 12행 추가
    work/drive12.py, run12.sh, run12b.sh   12차 레인 드라이버(4레인, finish 우선·det D 사전 기록, 클레임에 pid 시작 시각, 꼬리 2워커 러너)
    work/status12.py                12차 진행 한 줄 현황 (스텝·캐시·jet·det D)
    work/stage4_add_batch12.py      STAGE4_INDEX.json에 12차 8행 추가
    work/stage1_12.py, stage1_record12.py  12차 ① 생성 러너와 INDEPENDENT_CHECK.json 기록기
    work/summary12.py, gather12.py  BATCH_SUMMARY.json 갱신과 보고 수치 집계
    work/twist12.py                 12차 신규 인증 5행의 독립 ④ 기록
    work/drive15.py, run15.sh, run15d/e/f.sh  15차 레인 드라이버(4·2·1레인, 후반은 1레인 4워커 꼬리)와 슬라이스 러너
    work/status15.py                15차 진행 한 줄 현황
    work/indep15.py                 15차 독립 ① 슬라이스 러너(행별 --budget, 1,000스텝 체크포인트 재개)
    work/twist15.py, stage1_record15.py, stage4_add_batch15.py, summary15.py, gather15.py, doc15.py
                                    15차 독립 ④ 기록·① 기록·STAGE4 색인·요약·집계·문서 편집
    work/drive16.py, run16.sh       16차 레인 드라이버(1레인×4워커 순차, 스트레이 킬·클레임 초기화)와 러너
    work/drive17.py, run17.sh       17차 레인 드라이버(16차 사본)와 러너
    work/status17.py, indep17.py    17차 진행 한 줄 현황과 독립 ① 슬라이스 러너
    work/twist17.py, stage1_record17.py, stage4_add_batch17.py, summary17.py, gather17.py, doc17.py
                                    17차 독립 ④ 기록·① 기록·STAGE4 색인·요약·집계·문서 편집
    work/drive18.py, run18.sh       18차 레인 드라이버(17차 사본)와 러너
    work/status18.py, prog18.py     18차 진행 한 줄 현황과 진행률 요약(계획 대비 빌드 스텝)
    work/twist18.py, indep18.py     18차 독립 ④ 기록과 독립 ① 슬라이스 러너
    work/stage1_record18.py, stage4_add_batch18.py, summary18.py, gather18.py, doc18.py
                                    18차 ① 기록·STAGE4 색인·요약·집계·문서 편집
    work/drive19.py, run19.sh       19차 레인 드라이버(18차 사본)와 러너
    work/plan19.sh                  19차 병렬 계획 러너(행별 체크포인트 재개)
    work/status19.py, prog19.py     19차 진행 한 줄 현황과 진행률 요약
    work/twist19.py, indep19.py     19차 독립 ④ 기록과 독립 ① 슬라이스 러너
    work/indepv2.py                  전체 110행 독립 ① v2 재검증 슬라이스 러너(270초·1,000스텝 체크포인트 재개)
    work/stage1_record19.py, stage4_add_batch19.py, summary19.py, gather19.py, doc19.py
                                    19차 ① 기록·STAGE4 색인·요약·집계·문서 편집
    work/status16.py                16차 진행 한 줄 현황
    work/indep16.py                 16차 독립 ① 슬라이스 러너(행별 --budget, 1,000스텝 체크포인트 재개)
    work/twist16.py, stage1_record16.py, stage4_add_batch16.py, summary16.py, gather16.py, doc16.py
                                    16차 독립 ④ 기록·① 기록·STAGE4 색인·요약·집계·문서 편집
  astra_delivery/HHT6/               배포 엔진 — 무수정, SHA256SUMS 70항목 검증 통과
  out/BATCH_CERTIFICATION_PROGRESS.md  이 문서
```
