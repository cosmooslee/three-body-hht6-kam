# Planar unequal-mass four-body & five-body KAM certificates — extension packages (2026-12-25/26)

작성: 2026-12-26 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.

이 폴더는 2026-12-25~26에 마감한 평면(2D) 비등질량 N체 두 결과의 **공개 검증 패키지**다.
생산 파이프라인(핵심 엔진 소스)은 포함하지 않고, 인증서 JSON·단계별 판정 JSON·결과 보고서·
감사 스크립트만 담는다.

| 하위 폴더 | 내용 | 한 줄 결과 |
|---|---|---|
| `four_body_ext14/` | **4체 비등질량 53~55호 + 예비 m402** (extension 14, λ 3.80→4.20) | 4태그 × 19검사 = **76/76 PASS** (`verify_ext_v2.py`, rc=0) |
| `five_body_idx0/` | **5체 비등질량 7번째 후보 idx0** (`fv=(0.6,1,1,1.6)`, τ=16π) | 1~4단계 **PASS** (naive·sharp det 0 배제) · 독립 20D/16D 1·2·3단계 **PASS** (§27), `verify_idx0_5body.py` **18/18 PASS** |
| `five_body_all7_indep/` | **5체 비등질량 7종 독립 20D/16D 1·2·3단계 재검증 요약** (idx6·C4·idx1·idx2·idx3·idx5 산출물 + 통합 보고서; idx0 산출물은 `five_body_idx0/`) | 독립 20D/16D **7/7 ALL PASS** (idx6·C4·idx0·idx1·idx2·idx3·idx5; `verify_all7_indep.py` 97/97) · 4단계는 7종 모두 생산 산출물 PASS |

두 결과는 이 저장소의 3체·3D 트랙과 같은 4단계 KAM 인증 설계(① Krawczyk 존재, ② 선형 안정,
③ 4차 비공명, ④ Birkhoff twist `det D ≠ 0`)를 평면 4체(16D)·평면 5체(항성 1 + 행성 4, 16D)로
확장한 것이다. 4체는 누적 **55호(예비 포함 56개 인증서)**, 5체는 누적 **7종** 인증이 됐다.
5체 7종 **전부**(idx6·C4·idx0·idx1·idx2·idx3·idx5)가 1·2·3단계를 독립 20D/16D 검증기로 재확인해 **7/7 ALL PASS**다(§3, §32).
C4의 1단계 E 구간 겹침은 **15/18**(겹치지 않는 게이지 3행은 ~10⁻⁴⁸ 반올림 차이, 판정 무영향)이고, 4단계(naive·sharp det)는 7종 모두 생산 C 엔진 산출물이다.

---

## 1. `four_body_ext14/` — 4체 비등질량 53~55호 + 예비 m402

보고서: `four_body_ext14/RESULTS_EXTENSION_14.md` · 감사: `verify_ext_v2.py` → `verify_ext_v2_output.txt`
(4태그 19검사씩 **76/76 ALL CHECKS PASS**), 요약 `summary_ext14.json`·`audit_ext14.json`.
⚠ `audit_ext14.json`·`summary_ext14.json`의 `tool` 라벨은 원래 “3 x 19 = 57 checks”로 적혀 있었으나
실제 실행된 감사는 4태그 76검사다 — 패키징할 때 라벨만 “4 x 19 = 76 checks”로 정정했다(수치·stdout 불변).

| | **53호 `m401`** | **54호 `hept_m420`** | **55호 `dc_m409`** | 예비 `m402` (별도 감사) |
|---|---|---|---|---|
| 질량 | `m=(1, 401/100, 1, 401/100)` λ=4.01 | `m=(1, 21/5, 1, 21/5)` λ=4.20 | `m=(1, 409/100, 1, 409/100)` λ=4.09 | `m=(1, 402/100, 1, 402/100)` λ=4.02 |
| 가족 | 비-choreography θ=5π/12 | 별칠각형 θ=3π/7 | 이중 choreography θ=9π/22 | 비-choreography θ=5π/12 |
| 주기 | T=24 | T=56 | T=88 | T=24 |
| α (내림차순) | 0.4406710955, 0.0863472002, 0.0659443193, 0.0510817329 | 0.2157757698, 0.1244837587, 0.1017081720, 0.0811511028 | 0.4294746550, 0.3096556814, 0.2276650837, 0.0937853066 | 0.4408028343, 0.0863379112, 0.0658338040, 0.0509800875 |
| 1단계 Krawczyk k/r | 1.078e-12 (240스텝) | 1.969e-11 (560스텝) | 3.566e-11 (880스텝) | 1.182e-12 (240스텝) |
| 3단계 min gap | 1.6317e-3 | 2.2185e-3 | 7.1709e-3 | 1.5804e-3 |
| 4단계 det D (구간 반폭) | 3.5863538863 (1.166e-41) | 3.2416349828 (4.531e-24) | 150.0404083876 (1.611e-12) | 3.6237657347 (1.175e-41) |
| Krein 부호 | [1,1,1,1] | [1,1,1,−1] | [−1,1,1,1] | [1,1,1,1] |
| 4단계 꼬리 E₃ max | 9.050e-58 (480스텝) | 6.263e-54 (1120스텝) | 2.736e-58 (1760스텝) | 1.023e-57 (480스텝) |
| 독립 16D 검증 (1·3단계) | PASS (1.688e-13; 1.6318e-3) | PASS (2.052e-13; 2.2185e-3) | PASS (2.651e-13; 7.1709e-3) | PASS (2.719e-13; 1.5804e-3) |
| 감사 `verify_ext_v2.py` | **19/19** | **19/19** | **19/19** | **19/19** (별도) |

- `m401`·`hept_m420`은 N=64 부분 꼬리에서 E₃가 임계(1e-46)를 넘어 **조기 승격**으로 N=84에서 다시
  전파했다(`jet_tail_*_steps_N64.json` 부분 산출물 보존, N=64 전구간 완주 기록은 없음). `dc_m409`·`m402`는
  처음부터 N=84.
- 인증서: `m401_4body_certificate.json`, `hept_m420_4body_certificate.json`,
  `dc_m409_4body_certificate.json`, `m402_4body_certificate.json` — `overall` stage1–4 전부 `PASS`.
- 단계 데이터: `z_<tag>.json`(340-bit Arb 정제해), `stage1_<tag>.json`, `stage23_<tag>.json`,
  `stage4_<tag>.json`, `stage4_regression_<tag>.json`, `indep_<tag>_check.json`,
  `indep_frame_<tag>_stage{1,23}.json`, `jet_tail_<tag>_steps.json`, `<tag>_scan.json`(연속변형 스캔),
  `monodromy_<tag>_M.txt`, `ckpt_<tag>_stage23.json`, `screening_summary_ext14.json`.
- 재검증:
  ```bash
  cd expansion_4body_5body/four_body_ext14
  python3 verify_ext_v2.py          # → 4태그 각 19/19, ALL CHECKS PASS, rc=0 (JSON만 읽음, 외부 의존 없음)
  ```

### 한계 (원 보고서 §9)
- 4단계는 **계산 구간 인증**(det D≠0 구간 포위)이며 비선형 KAM 정리 전체를 닫은 것은 아니다(1–52호와 동일).
- 4단계 제트는 생산 C 엔진(`_fast4u8d`)으로만 계산(독립 재구현 없음), 1단계 해의 위치 이동이 제트에 주는
  변화는 별도 봉쇄하지 않는다(1–52호와 동일).
- `hept_m420`의 det D 구간폭 4.5315e-24는 이 확장의 세 궤도 중 가장 넓다(|det D|/폭 ≈ 7.2e23).
- 예비 `m402`는 3태그 감사에 넣지 않고 별도 19/19만 기록했다.
- 임계값 완화 0건, 기존 산출물(1–52호) 수정 0건.

---

## 2. `five_body_idx0/` — 5체 비등질량 7번째 후보 `idx0`

보고서: `five_body_idx0/RESULTS_5BODY_UNEQUAL.md` **§26~§31(15~20차)** · 감사: `verify_idx0_5body.py` → **18/18 PASS** · 독립 재검증: `indep5u_idx0_result.json` (`all_pass=true`).

- 후보: **idx0** `fv=(0.6, 1, 1, 1.6)` (항성 1 + 행성 4 비대칭 상대주기궤도), τ = 16π = 50.265482, T = τ.
  1~3단계는 2026-12-24 인증 완료(`stage1_idx0.json` PASS·inside True, `stage23_idx0.json` stage2/3 PASS).
- v2 전파: k=616 → **k=1048 (t=τ)** 완주, 수용 1048 · 기각 0 · 실패 0; 최종 전파 반경
  **[1.12e-31, 8.53e-24, 9.81e-16]**.
- 4단계 naive(`stage4_idx0_N98.json`, 42.7 s): **PASS** —
  det D ∈ [−8.9837708×10²⁶, −8.9836478×10²⁶], 중심 −8.983709294×10²⁶, 반폭 6.1502×10²¹(상대 6.85×10⁻⁶),
  0 배제, `twist_ok=True`. Krein 전부 +1, 비공명 각 간격 1.3354×10⁻⁵, λ곱 간극 8.4008×10⁻⁵.
- 4단계 sharp(`stage4_idx0_N98_v2_sharp.json`, 43.8 s): **PASS (sharp det)** —
  det(I+E) ∈ [0.999999851780736, 1.000000148219264] (폭 1.482×10⁻⁷),
  det D_sharp ∈ [−8.9837106076×10²⁶, −8.9837079445×10²⁶] (반폭 1.3316×10²⁰), 0 배제.
- α 진단(`diag_alpha_idx0_v2.json`): Rump 근 ⊂ stage2 λ 볼 **6/6 True**, overlap 6/6;
  Rump λ 선택(A) PASS, stage2 λ 볼 선택(B)·교집합(C)은 INCONCLUSIVE(idx1~3·idx5와 동일 양상).
- 판정: 비등질량 5체 twist 비퇴화 **일곱 번째** 엄격 인증(idx6, C4, idx2, idx3, idx1, idx5에 이어).

### 독립 20D/16D 재검증 (§27, 16차 — 2026-12-26 04:36–04:55 KST)
`indep5u_idx0.py`(§16 idx6 검증기 복제, `IDX=0`·파일명만 변경, 생산 산출물 무수정)로 1·2·3단계를 다시 계산했다
(독립 20D 데카르트 acb_series Picard, M=40, h=1/20, 235 bit; 1코어 `nice -n 19`, 16.5분, 1040 수용·46 기각).
- **1단계 Krawczyk (r=5×10⁻²²): PASS** — ‖I−CJ‖ **3.007×10⁻⁹**(생산자 0.0330), 상한비 **1.144×10⁻⁶**(0.1388), inside=True, new_r **5.718×10⁻²⁸**(생산자 6.942×10⁻²³), cond(J) 9.089×10⁶, E 구간 18/18 겹침.
- **2단계 스펙트럼 (r_box=1×10⁻³⁴): PASS** — M16 폭 3.92×10⁻¹⁵, 심플렉틱 결함 16×16 최대 2.20×10⁻¹⁷·12×12 1.10×10⁻¹⁶(0 포함), S≻0(최소 여유 0.9999999991), Gershgorin 원판 12개 서로소(분리비 6.18×10⁷) ⇒ 타원 6쌍, α 구간 생산자와 **6/6 겹침**(중점차 최대 2.08×10⁻¹⁷, 구간 반경 ~1.7×10⁴배 좁음).
- **3단계 Z⁶ 4차 비공명: PASS** — 1288개 k 공명 0, 최소 간극 **1.33704×10⁻⁵** (k=(−1,−1,1,0,0,0), dist 1.3370355453×10⁻⁵ — 생산자 dist와 동일, 반경 9.87×10⁻¹³).
- 비교 요약: `indep5u_idx0_result.json` (conclusion `all_pass = true`; 생산자 1·2·3단계 PASS와 일관).

### 파일
- `stage1_idx0.json`, `stage23_idx0.json` — 1~3단계 판정(6 타원쌍, k-벡터 1288개 비공명).
- `jet12_idx0_N98_v2_tail_steps.json` — 1048스텝 꼬리 봉쇄 전파 기록(E₃ max 7.85×10⁻³², k=975).
- `stage4_idx0_N98.json`, `stage4_idx0_N98_v2_sharp.json` — 4단계 naive·sharp 판정.
- `diag_alpha_idx0_v2.json`, `diag_alpha_idx0_v2.log` — α 정합 진단.
- `stage4_idx0_n98_naive.log`, `stage4_idx0_n98_sharp.log`, `cert_*.log`, `run_jet12_idx0_N98_v2_session.log`.
- `cert_setup_idx0.json`, `adapt_ckpt_idx0.json`, `u_idx0_arb.json`, `newton_idx0_best.json`,
  `kraw_idx0_iterations.json` — 후보 셋업·정제·1단계 기록.
- `indep5u_idx0.py`, `indep5u_idx0_compare.py` — 독립 20D/16D 1·2·3단계 검증기와 생산자 대조 스크립트(§27).
- `indep5u_idx0_stage1.json`, `indep5u_idx0_stage23.json`, `indep5u_idx0_result.json` — 독립 1·2·3단계 결과·비교 요약(PASS, PASS, PASS).
- `indep5u_idx0_frame1.json`, `indep5u_idx0_frame23.json` — 독립 검증 체크포인트(1040스텝, nrej=46, Lb_max 7.833).
- `RESULTS_5BODY_UNEQUAL.md` — 비등질량 5체 트랙 전체 보고서(§26이 idx0 인증, §27이 idx0 독립 재검증, §28~§31이 idx1·idx2·idx3·idx5 독립 재검증, §32가 C4 독립 재검증; §16은 idx6 독립 재검증). 같은 사본이 `five_body_all7_indep/`에도 있다.
- 재검증:
  ```bash
  cd expansion_4body_5body/five_body_idx0
  python3 verify_idx0_5body.py      # → 18/18 checks pass, ALL CHECKS PASS, rc=0 (JSON만 읽음)
  ```

### 한계 (§26.4)
- det D 여유: naive 상대 반폭 6.85×10⁻⁶, sharp 1.482×10⁻⁷ — 0 배제는 명확하지만 idx5보다 여유가 작다.
- λ 선택 의존(stage2 α 볼로는 INCONCLUSIVE)은 idx1~3·idx5와 동일. 정규형 대각화는 Rump λ에 의존.
- 독립 20D/16D 재검증(§27): 1·2·3단계 **PASS** (‖I−CJ‖ 3.007×10⁻⁹, α 6/6 겹침, 1288 k 비공명, 최소 간극 1.33704×10⁻⁵). 남은 한계: 4단계는 생산 C 엔진 산출물 그대로(독립 재구현 아님), idx6 회차의 (A) 4단계 재현성·(B) 고정 기저 B0 오차 전파·(C) symplectic 중점 잔차 점검은 idx0에 대해 하지 않았고, 2단계 M16 폭은 생산자(2.28×10⁻¹⁷)보다 ~170배 넓다(환원 후 Bblk 폭은 ~1.9×10⁴배 좁음). idx1·idx2·idx3·idx5는 §28~§31, C4는 §32에서 독립 재검증 완료(§3).
- gf 표 = C4 L+12 모델(`gf_idx2_c4shift12.json`) 재사용; 모델 투영 대비 최종 반경 검증은 별도 기록 없음.
- 4단계도 **계산 구간 인증**이며 비선형 KAM 정리 전체를 닫은 것은 아니다.

---

## 3. `five_body_all7_indep/` — 5체 비등질량 7종 독립 20D/16D 검증 완료 요약표 (7/7 ALL PASS)

5체 비등질량 후보 7종(idx6·C4·idx2·idx3·idx1·idx5·idx0)의 1·2·3단계를, 생산자 모듈을 하나도
import하지 않는 **독립 20D/16D 검증기**(`indep5u_idx*.py`·`indep5u_c4.py`: 20D 데카르트 `acb_series` Picard
M=40·h=1/20·235 bit + 16D 속도차트 + 18D Krawczyk + 12×12 환원/Cayley–S/Gershgorin + 3단계
1288 k 열거, 자체 구현)로 다시 계산한 결과다(`RESULTS_5BODY_UNEQUAL.md` §16(idx6)·§27(idx0)·
§28(idx1)·§29(idx2)·§30(idx3)·§31(idx5)·§32(C4)).

- **독립 20D/16D 1·2·3단계 PASS: 7종(7/7)** — idx6·C4·idx0·idx1·idx2·idx3·idx5. `indep5u_*_result.json` 6종은 `conclusion.all_pass=true`이고, idx6은 `indep5u_idx6_summary.json`의 `stage1_independent.ours_verdict`·`stage23_independent.ours_verdict_stage2/3`가 모두 PASS다. `verify_all7_indep.py`가 7종의 결과·단계 판정을 기계적으로 확인한다(**7/7 orbits PASS, 97/97 checks, rc=0**).
  - idx0의 독립 산출물 7종(`indep5u_idx0.py`, `indep5u_idx0_compare.py`, `indep5u_idx0_stage1.json`, `indep5u_idx0_stage23.json`, `indep5u_idx0_result.json`, `indep5u_idx0_frame1.json`, `indep5u_idx0_frame23.json`)은 옆 폴더 `five_body_idx0/`에 있다(§2).
  - 이 폴더에는 idx6·C4·idx1·idx2·idx3·idx5의 독립 산출물(45파일: idx1·idx2·idx3·idx5 각 7종, idx6 7종(compare 요약 `indep5u_idx6_summary.json`), C4 9종(`setup_c4.py`, `cert_setup_c4.json`, `indep5u_c4.py`, `indep5u_c4_compare.py`, `indep5u_c4_stage1.json`, `indep5u_c4_stage23.json`, `indep5u_c4_result.json`, `indep5u_c4_frame1.json`, `indep5u_c4_frame23.json`))과 최신 통합 보고서 `RESULTS_5BODY_UNEQUAL.md`(§1~§32), `verify_all7_indep.py`가 있다.
- **C4 `fv=(1,1,1,1.4)`도 §32에서 독립 20D/16D 1·2·3단계 PASS** — ‖I−CJ‖ 5.659×10⁻⁹(생산자 Arb 3.058×10⁻⁶, 생산자 상자 r 1.518×10⁻³¹), 상한비 5.659×10⁻⁹, new_r 2.830×10⁻³⁰, α 6/6 겹침(S 여유 0.9999999913, 원판 분리비 4.41×10⁷), 1288 k 비공명·최소 간극 2.04181×10⁻⁶(k=(−1,−2,1,0,0,0)). 정직 한계: 1단계 E 구간 겹침 **15/18**(게이지 3행 ~10⁻⁴⁸ 반올림 차이, 판정 무영향), 2단계 M16 폭 1.75×10⁻¹⁴가 생산자 200-bit 재증명보다 ~10⁵배 넓다.
- **4단계(Birkhoff twist)는 7종 모두 생산 C 엔진 산출물**이며 독립 재구현이 아니다(naive·sharp det). C4 4단계는 sharp det PASS(`stage4_c4_N98_v2_sharp.json`; naive det는 INCONCLUSIVE).

| # | 후보 | `fv=(m₁,m₂,m₃,m₄)` | 독립 1단계 ‖I−CJ‖ (생산자) | 상한비 | new_r | 독립 2단계 α 6/6 · S 여유 · 원판 분리비 | 독립 3단계 최소 간극 (k) | 4단계 (생산 산출물) | 판정 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **idx6** | `(2,1,1,1)` | 8.07×10⁻⁶ (0.155) | 1.04×10⁻⁵ | 5.21×10⁻²⁷ | 6/6 · 0.9999999970 · 1.07×10⁸ | 1.49444×10⁻⁵ ((−2,−1,1,0,0,0)) | PASS (naive det; detD −3.1686×10²⁷ ± 5.89×10²⁴) | **독립 1·2·3 PASS** |
| 2 | **C4** | `(1,1,1,1.4)` | 5.659×10⁻⁹ (3.058×10⁻⁶) | 5.659×10⁻⁹ | 2.830×10⁻³⁰ | 6/6 · 0.9999999913 · 4.41×10⁷ | 2.04181×10⁻⁶ ((−1,−2,1,0,0,0)) | PASS (sharp det [−3.860×10²⁸, −2.555×10²⁸]; naive INCONCLUSIVE) | **독립 1·2·3 PASS** |
| 3 | **idx2** | `(1,1,0.5,1)` | 8.648×10⁻⁹ (0.05640) | 4.730×10⁻⁷ | 2.365×10⁻²⁸ | 6/6 · 0.9999999977 · 8.16×10⁷ | 2.45204×10⁻⁵ ((−2,1,0,0,0,0)) | PASS (naive+sharp det) | **독립 1·2·3 PASS** |
| 4 | **idx3** | `(1,1,0.7,1)` | 3.544×10⁻⁸ (0.1093) | 7.171×10⁻⁷ | 3.586×10⁻²⁸ | 6/6 · 0.9999999953 · 7.41×10⁷ | 1.14782×10⁻⁵ ((−1,−2,1,0,0,0)) | PASS (naive+sharp det) | **독립 1·2·3 PASS** |
| 5 | **idx1** | `(1,0.5,1,1)` | 2.293×10⁻⁹ (0.05143) | 1.129×10⁻⁶ | 5.643×10⁻²⁸ | 6/6 · 0.9999999936 · 5.26×10⁷ | 2.27251×10⁻⁵ ((−1,0,0,0,0,0)) | PASS (naive+sharp det) | **독립 1·2·3 PASS** |
| 6 | **idx5** | `(1,1,1,2)` | 1.353×10⁻⁸ (0.07849) | 7.322×10⁻⁷ | 3.661×10⁻²⁸ | 6/6 · 0.9999999978 · 7.87×10⁷ | 8.71426×10⁻⁶ ((−1,2,−1,0,0,0)) | PASS (naive+sharp det) | **독립 1·2·3 PASS** |
| 7 | **idx0** | `(0.6,1,1,1.6)` | 3.007×10⁻⁹ (0.0330) | 1.144×10⁻⁶ | 5.718×10⁻²⁸ | 6/6 · 0.9999999991 · 6.18×10⁷ | 1.33704×10⁻⁵ ((−1,−1,1,0,0,0)) | PASS (naive+sharp det; sharp 반폭 1.3316×10²⁰) | **독립 1·2·3 PASS** |

- 공통: 독립 1단계는 상자 r=5×10⁻²², 2단계는 r_box=1×10⁻³⁴, `inside=True`(K⊂int Z), E 구간 18/18 생산자 E와 겹침(단, C4는 **15/18** — 게이지 3행 ~10⁻⁴⁸ 반올림 차이, §32.1), α 구간 생산자와 6/6 겹침(중점차 ≤1.6×10⁻¹⁶; C4 ≤1.39×10⁻¹⁷), 1288개 k 전부 비공명(공명 0)이다.
- 4단계 detD (생산 C 산출물, JSON `detD_width`=반폭): idx6 −3.168614×10²⁷ ± 5.8875×10²⁴ · idx2 −1.971901344×10²⁶ ± 9.147×10¹⁷ · idx3 −4.551836398×10²⁷ ± 7.1666×10²⁰ · idx1 −6.572170958×10²⁸ ± 2.4781×10²³ · idx5 −3.925334767×10²⁵ ± 8.1186×10¹⁹ · idx0 −8.983709294×10²⁶ ± 6.1502×10²¹ · C4 sharp det [−3.860×10²⁸, −2.555×10²⁸] (naive INCONCLUSIVE) — 모두 0 배제.
- 7종 완결성 감사: `python3 verify_all7_indep.py` → **7/7 orbits PASS, 97/97 checks, ALL CHECKS PASS, rc=0** (JSON만 읽음, 외부 의존 없음).
- 재현(부분): 이 폴더의 JSON은 정적 결과이며, `indep5u_idx*.py`·`indep5u_c4.py`를 다시 돌리려면 python-flint와 생산자 계 데이터(`candidate_stars.json`, `u_idx*_arb.json`·`u_asym_arb.json`, idx0만 동봉된 `cert_setup_idx0.json` 외의 `cert_setup_idx*.json`, C4는 동봉된 `cert_setup_c4.json`)가 필요하다. 스크립트는 1코어·`OMP_NUM_THREADS=1 nice -n 19 python3 indep5u_idxN.py stage1|stage23 --budget 250`(체크포인트 재개), 궤도당 ~16분. C4는 `python3 setup_c4.py`로 `cert_setup_c4.json`을 생성한 뒤 같은 명령(`indep5u_c4.py`)을 쓴다.

### 정직한 한계 (§3)
- **C4의 정직한 한계**: (1) 1단계 E 구간 겹침은 **15/18** — 겹치지 않는 3행은 게이지 행의 ~10⁻⁴⁸ 반올림 수준 차이이며 |CE| 최대 6.98×10⁻⁴⁰ ≪ 상자 r=5×10⁻²²로 판정 무영향(§32.1·§32.4). (2) 2단계 M16 폭 1.75×10⁻¹⁴·R12 폭 2.71×10⁻¹⁴·Bblk 폭 5.51×10⁻¹¹은 생산자 200-bit 재증명보다 ~10⁵배 넓다(α 6/6 겹침·S≻0·원판 서로소 4.41×10⁷·중점차 ≤1.39×10⁻¹⁷로 판정은 일관). (3) 독립 상자 r=5×10⁻²²는 생산자 상자 1.518×10⁻³¹보다 훨씬 넓다. (4) `cert_setup_c4.json`은 생산자에 없던 파일이라 `setup_c4.py`로 새로 만들었다(생산자 `run_asym_cert.py`와 같은 yref/fref/gref/wvec·drop=(13,14); 인증 근 `u_asym_arb.json`).
- **4단계는 전부 생산 산출물**(독립 재구현 아님): 4단계 naive·sharp det 판정은 생산 C 엔진(`stage4_*_N98*.json`)을 그대로 쓴다.
- idx6 회차의 (A) 4단계 재현성·(B) 고정 기저 B0 오차 전파·(C) symplectic 중점 잔차 점검은 idx6에만 수행했고 idx0·idx1·idx2·idx3·idx5·C4에는 하지 않았다.
- 2단계 M16 폭은 생산자보다 idx6 ~570배·idx0 ~170배·idx1 ~320배·idx2 ~370배·idx3 ~380배·idx5 ~390배·C4 ~10⁵배 넓다(독립 검증기의 적응 h 기준이 느슨). 환원 후 Bblk 폭은 idx0·idx1·idx2·idx3·idx5는 오히려 독립 쪽이 더 좁고(C4는 5.51×10⁻¹¹로 생산자 5.81×10⁻¹⁶보다 넓음) 판정은 일관이다.
- 독립 검증기 `indep5u_idx*.py`는 `indep5u_idx6.py`(idx0·idx1 등은 `indep5u_idx0.py`, C4 `indep5u_c4.py`는 `indep5u_idx0.py` 복제 — IDX=4·입력 `u_asym_arb.json`·`cert_setup_c4.json`)의 복제이며(IDX·파일명·orbit 문구만 변경) 계 데이터(`cert_setup_idx*.json`의 yref/fref/gref/wvec·drop·τ₀, `u_idx*_arb.json`, `candidate_stars.json`, C4는 `cert_setup_c4.json`·`u_asym_arb.json`)는 생산자와 공유한다.
- 2단계 λ 선택 의존: Rump λ 선택(A) PASS, stage2 λ 볼 선택(B)·교집합(C)은 INCONCLUSIVE(idx1~3·idx5·idx0에서 동일 양상).
- 1단계 해의 위치 이동이 4단계 제트에 주는 변화는 별도 봉쇄하지 않는다. gf 표는 C4 L+12 모델(`gf_idx2_c4shift12.json`) 재사용이며 모델 투영 대비 최종 반경 검증은 없다.
- 4단계는 **계산 구간 인증**이며 비선형 KAM 정리 전체를 닫은 것은 아니다.

---

## 4. 공개 범위와 체크섬

- **포함**: 인증서·단계 판정 JSON, 결과 보고서(MD), 감사 스크립트(`verify_ext_v2.py`, `verify_idx0_5body.py`, `verify_all7_indep.py`, `indep5u_idx*.py`, `indep5u_c4.py`, `setup_c4.py`, `indep5u_idx*_compare.py`, `indep5u_c4_compare.py`),
  감사 출력·요약 JSON, 연속변형 스캔 JSON.
- **제외(비공개 유지)**: 생산 엔진·솔버 소스(`_fast4u8d.c/.so`, `fast4u8d.py`, `nb4u_arb.py`,
  `normalform8d.py`, `cert_*.py`, `run_*.py`, `drive_*.py` 등), 스텝 캐시(`cache/*.pkl`), `vericore`.
- 체크섬: 이 폴더의 `SHA256SUMS`·`MD5SUMS`(하위 폴더 파일 전체 136항목, 자기 자신 제외).
  ```bash
  cd expansion_4body_5body
  sha256sum -c SHA256SUMS && md5sum -c MD5SUMS
  ```
- 공통 주의: 동료심사 전 초안이며 우선권 주장 없음. 이 패키지의 통과는 위 4단계 인증 설계의
  계산 구간 인증 결과이지, 비선형 KAM 정리의 완전한 증명이 아니다.
