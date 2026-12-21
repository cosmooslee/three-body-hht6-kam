# 3D 3체 KAM 인증 — 초고속 C 확장 엔진(`_fast8d.c`) + 다중 궤도 인증 결과

작업 폴더: `three-body-kam/expansion_3d_unequal/three_d_c_engine/`
읽기 전용 원본: `three_d_pilot/`, `fast_engine/` (수정 없음). 모든 실행 `workers = 2` 이하.

---

## 0. 요약 (핵심 수치)

| 항목 | 값 |
|---|---|
| C 엔진 | `_fast8d.c` (+ `vf8_ext.inc`, `jet8.inc`, `build_fast8d.py`, `fast8d.py`, `local8d_fast.py`) |
| 확장 단위 가속 | `series_ext` arb **3.1×**, acb 1.1× · `fixed8` deg3 **2.67×** (2.36s vs 6.32s), deg2 2.41×, deg1 1.61× |
| 스텝 종합 속도 | piece8 평균 **3.20s vs 6.04s = 1.89×** (4스텝 실측, 최대 2.34×); 10스텝 C 평균 3.21s (3.12–3.37s) |
| O₉(1.0) 전수 회귀 (2,868스텝, 3.80M 구간) | `D` 제트 3,762,816구간 중 **표시자리 100% 일치 (중심값 비트 동일)**, 구간 반지름만 최대 2.5e-32 차; `yenc` 22,944 전부 비트 동일; `dist` 2,868 전부 동일; 꼬리 바운드 b는 8자리 일치 (최대 상대차 1.5e-8) |
| O₉(1.0) 재검증 | C 캐시로 verify+finish 재실행 → **CERTIFIED**, K/r = 1.312434547548799e-13 (원본과 동일), α·jet 반지름·detD 일치 (인증서 `orbits/o9/cert_o9.json`) |
| 추가 인증 궤도 | **5개 CERTIFIED** — `O_2(0.6)`, `O_2(1.4)`, `O_2(1.6)`, `O_4(2.0)`, `O_2(0.4)` (m1=m2=1, m3=0.6 / 1.4 / 1.6 / 2.0 / 0.4) |
| 독립 ① 이중 검증 | 5개 궤도 모두 `indep_3d_multi.py` PASS (235비트 고정소수점 독립 검증기, 각 `orbits/<tag>/independent1.json`) |
| 인증서 경로 | `orbits/o2_m06/cert_o2_m06.json` · `orbits/o2_m14/cert_o2_m14.json` · `orbits/o2_m16/cert_o2_m16.json` · `orbits/o4_m20/cert_o4_m20.json` · `orbits/o2_m04/cert_o2_m04.json` |
| 확장(T≥15) 스크리닝·추가 궤도 | **O₁(1.5) (`o1_m15`) CERTIFIED + 독립 ① PASS** — 신규 패밀리 O₁, T=17.859, α=[0.42141, 0.38794, 0.10625], 갭 0.01162, detD∈[−99.81, −98.12] (§2.6.2) · **O₇(1.9) (`o7_m19`, T=10.607) CERTIFIED + 독립 ① PASS** — α=[0.42270, 0.11018, 0.019491], 갭 0.019491, detD∈[−9.5784, −9.5002] (§2.6.3) · **O₂₁(0.7) (`o21_m07`, T=21.276) CERTIFIED + 독립 ① PASS** — α=[0.42448, 0.10835, 0.02102], 갭 0.02102 / 0.13196, detD∈[−258.51, −251.64]; 독립 ① 8,056스텝 PASS (교차 20, K/r 5.33e-10, T/2 3.00e-10, peak 7.69e-25, chain_tolerance 2e-24) (§2.6.5) · **O₃₆(0.9) (`o36_m09`, T=31.731) CERTIFIED + 독립 ① PASS** — α=[0.42533, 0.15940, 0.11337], 갭 0.006844 / 0.04300, detD∈[−994.32, −994.15]; 독립 ① 7,316스텝 PASS (교차 28, K/r 5.12e-9, T/2 1.69e-9, peak 4.24e-25, chain_tolerance 2e-24); 확장 스크리닝 4행 모두 인증 (§2.6.6) |

---

## 1. 1단계 — 초고속 C 엔진 구축·벤치마크·회귀

### 1.1 구성

| 파일 | 내용 |
|---|---|
| `build_fast8d.py` | `zig cc`(ziglang 0.17.1) + `fast_engine/_toolchain/{flint,gmpinc,mpfrinc}` + python-flint 내장 `libflint`로 `_fast8d.c` 컴파일 → `_fast8d.cpython-312-x86_64-linux-gnu.so` |
| `_fast8d.c` | 모듈 glue: packed-arb/acb 변환, `Fr`(질량·프레임 상수 17개) 파싱, `series_ext_arb/acb`(17D Picard 시간-테일러: arb_poly 직접 연산), `fixed8`(8변수 3차 공간 제트 재귀), `set_prec`, 테스트용 `jet_dbg`/`jet_op` |
| `vf8_ext.inc` | `chart8d.vecfield8_ext`(17D 확장 벡터장)의 arb/acb 시리즈 판 — Python 식 순서 그대로 전사 (`SER_ARB`/`SER_ACB` 2회 인스턴스화) |
| `jet8.inc` | 8변수 3차 공간 제트(165 단항식: 차수 0/1/2/3 = 1/8/36/120) 연산(add/sub/neg/scalar/power/sin/cos, `local8d.Multi` 그대로) + `local8d.vecfield8_direct`의 제트 판 |
| `fast8d.py` | Python 래퍼: `fr_packed(fr)`, `series_ext(y0, fr, N)`, `fixed8(B, fr, h, N, deg)` (arb_mat 반환/ packed 모드) |
| `local8d_fast.py` | `local8d.piece8` 대체(드롭인): C `series_ext` + C `fixed8` + 나머지 동일(Python `tail_for_step`, `evaluate_poly`, 차트 튜브 검사) |

산술 일치 전략: Python의 연산 순서(좌결합 순서 포함)를 식 단위로 그대로 옮김. 디버깅 과정에서 C 전사의 미묘한 차이 4건을 찾아 수정:
(1) `r = sqrt(mu² − z²)` 인자의 이중 부정(`__rsub__` = `-self + o`를 `neg_add_scalar`로 옮길 때 `-`가 두 번 들어감),
(2) `dU_db`에서 스칼라곱 결과를 `t2`에 써 놓고 `t`(0)을 곱함,
(3) `mu3*b*b`·`mu3*c*c`를 Python은 `(mu3*b)*b`로 계산하는데 C는 `mu3*(b*b)`로 계산(결합 순서 차 → 반지름 ULP 차),
(4) 제트 풀 상한 초과(실행 NEWP 400개 > 풀 120 → 상한 600으로).

### 1.2 단일 연산 벤치마크 (200비트, 1코어)

| 연산 | Python (three_d_pilot) | C (`_fast8d`) | 배수 |
|---|---|---|---|
| `series_ext` arb, N=40 (플랜 스텝 0 입력) | 227 ms | 73 ms | **3.1×** |
| `series_ext` acb, M=44 (복소 상자) | 153 ms | 141 ms | 1.1× |
| `fixed8` deg 1 | 0.054 s | 0.034 s | 1.61× |
| `fixed8` deg 2 | 0.899 s | 0.373 s | 2.41× |
| `fixed8` deg 3 | 6.32 s | 2.36 s | **2.67×** |
| C 내부 분해 (deg3) | — | d1 0.017s + d2 0.26s + d3 1.68s (mullow 69,033회, 1.35s) + 시간행렬 재귀 ~0.4s | — |

참고(FLINT 마이크로벤치 `micro3.c`, `micro4.c`): `arb_poly_mullow` 길이 40, 200비트 구간 = 6.0–9.6µs / `acb_poly_mullow` 14.8µs / `add_series` 0.9–1.1µs.
→ C fixed8의 남은 병목은 Python 오버헤드가 아니라 FLINT `arb_poly_mullow` 자체이며, 제트 풀(약 100MB)의 산재한 계수 배열로 인한 캐시 미스가 마이크로벤치(6µs) 대비 ~3×를 차지하는 것으로 추정(시간 한계로 추가 구조 개선은 하지 않음).

### 1.3 스텝 종합 (piece8, 실측)

| 스텝 | C `local8d_fast.piece8` | 기존 Python `local8d.piece8` | 배수 |
|---|---|---|---|
| 0 | 3.08 s | 7.22 s | 2.34× |
| 1 | 3.26 s | 5.67 s | 1.74× |
| 2 | 3.24 s | 5.58 s | 1.72× |
| 3 | 3.23 s | 5.70 s | 1.77× |
| **평균** | **3.20 s** | **6.04 s** | **1.89×** |

10스텝 C 타임(대조만): 3.26, 3.18, 3.25, 3.24, 3.13, 3.12, 3.16, 3.37, 3.14, 3.22 s (평균 3.207 s). (`bench_10steps_fast.json`, `bench_4steps_py.json`)

### 1.4 O₉(1.0) 회귀 검증 — 10스텝 및 전수 2,868스텝

- **10스텝 대조** (`compare_steps.py`, `bench_10steps_fast.json`): 기존 `cache8d.p0.jsonl` 0~9스텝과 비교 — `D` 제트 중간값 상대차 ≤ 2.1e-57, 반지름차 ≤ 1e-65 수준; 구간 표시자리 전부 일치, 꼬리 바운드 b만 상대 2e-9(약 9자리 일치).
- **전수 회귀** (`orbits/o9/`에 C 엔진으로 2,868스텝 재빌드, `compare_cache.py ../three_d_pilot cache8d orbits/o9 cache`):

| 부분 | 구간 수 | 비트 동일 | 표시자리 일치 | 최대 중심값 차 | 최대 반지름 차 |
|---|---|---|---|---|---|
| `D` (3차 제트 3층) | 3,762,816 | 3,760,358 (99.93%) | **3,762,816 (100%)** | 0 (중심값 비트 동일) | 2.47e-32 |
| `yenc` (끝점 8성분) | 22,944 | 22,944 | 22,944 | 0 | 0 |
| `diag` (튜브 b, 도함수, 끝점 b, 꼬리 b) | 11,472 | 9,947 | 9,947 (65%는 차이) | 5.78e-48 (꼬리 b, 상대 1.5e-8) | 0 |
| `dist` (최소거리 man_exp) | 2,868 | 2,868 | 2,868 | — | — |

(결과 `dist`·`yenc` 완전 동일, 제트 값 100% 동일 표시자리. 차이는 f80-꼬리 바운드 값 b의 8번째 자리와 반지름 ULP뿐 → 본질적으로 "표시 자리·구간 일치" 조건 충족.)

- **C 캐시로 검증 파이프라인 재실행**: `verify_multi.py o9 1e-33 1e-27` → K/r = 1.312434547548799e-13, T/2 Krawczyk PASS, S6(K)⊂X, 12 crossings, maxdev 1.215e-28, tail 5.66e-40; `finish_multi.py o9` → **CERTIFIED**, α [0.4735021072679792, 0.27556455131746205, 0.05865572884422942], detD [−49745.6310, −49745.5530], jet radii [4.699e-25, 1.158e-14, 1.833e-4] — 원본 `o9_certified_certificate.json`과 같은 수치.

---

## 2. 2단계 — 3D 카탈로그 다중 궤도 스크리닝·인증

### 2.1 후보 선별 (`screen3d.py`, `screen_half.py`, `select_candidates.py`, `candidates.json`)

카탈로그 `data/initial-condition-of-3D-periodic-orbits.txt` (10,059행) 중 선형안정(S) 궤도:
- T<15: 40개 (전체 S 1,996개). 12×12 Jacobi 모노드로미(해석적 변분, DOP853)로 S 궤도 확인 → 3 타원쌍 α, 비공명 갭(1≤|k|₁≤4, k∈Z³), r_min, bdot(0)>0,
- **T/2 환원-좌표 복귀 조건**(verify8d의 "T/2 S-fixed Krawczyk 박스"가 O₉처럼 성립하려면 t=T/2에서의 환원 차트 좌표 (a,c,Z,pa,pc,φ mod 2π)가 t=0과 같아야 함; body-frame (q,p,M) 비교): T<15 중 15개 통과,
- 구면 차트용 f3 최적화: `min_f3 max_t |M_body(t)·f3| / μ` (작은 외접 구면 캡) → c_min; c_min<1 이면 차트가 전 궤도에서 정칙.

15개 후보(전부 통과):

| 궤도 | T | c_min | 비공명 갭(α) | r_min | 상태 |
|---|---|---|---|---|---|
| O2(0.6) | 4.633 | 0.224 | 0.02048 | 0.101 | **CERTIFIED** |
| O2(1.4) | 8.567 | 0.258 | 0.00492 | 0.100 | **CERTIFIED** |
| O2(1.6) | 9.325 | 0.350 | 0.01386 | 0.155 | **CERTIFIED** |
| O4(2.0) | 10.846 | 0.214 | 0.01056 | 0.059 | **CERTIFIED** |
| O2(0.4) | 12.732 | 0.182 | 0.00583 | 0.066 | **CERTIFIED** |
| (그 외 10개: O2(0.5), O1(0.3), O4(1.0), O5(1.2), O3(1.3), O6(1.7), O4(1.6), O8(1.7), O2(1.8), O7(1.9)) | | | | | 갭 작음 또는 r_min≤0.045로 제외 |

질량: m1=m2=1, m3는 정확 유리수(fmpq: 0.6=3/5, 1.4=7/5, 1.6=8/5; ArbMasses·TaylorStep 모두 arb 질량으로 처리).
초기조건 패밀리(임의 m3): r1=(−1,0,0), r2=(1,0,0), r3=(0,0,z0), v1=(vx,vy,vz), v2=(vx,vy,−vz), v3=(−2vx/m3, −2vy/m3, 0); Jacobi 12D yd = −(1+2/m3)(vx,vy,0).

### 2.2 공통 파이프라인 (`multi_pipeline.py`, `verify_multi.py`, `finish_multi.py`)

1. **400비트 Gauss-Newton 정제** (`multi_pipeline.py refine TAG`): 미지수 (z0,vx,vy,vz,T), T/2에서 Fix(S) 조건 r1−Rz r2=0, v1+Rz v2=0 (6개) — 수렴 |F| ~1e-75. (T/2에서 Fix(S) 9조건 중 나머지 3개는 구조적으로 성립.)
2. **프레임** (`frame TAG`): μ, E, L0, 최적화 f3_raw로 Section6D→Frame8, x6*=(a,c,Z*,0,0,0), y8*=embed8(x6*); |y8*−chart(y0)| ~1e-59, bdot(0)>0 확인.
3. **플랜** (`plan TAG`): N=40(시간 Taylor), M=44(꼬리), space=2e-5, width=1e-80, Hmax=1/128, tol=1e-30 — piece8의 꼬리 판정식 `tail_for_step(c17,h,40,44) ≤ 1e-30`을 그대로 만족하도록 이분법; 스텝 중심은 dyadic.
4. **캐시 빌드** (`build TAG`, C 엔진, 2 워커): `orbits/<tag>/cache.p{k}.jsonl` (샤드 1000, 헤더 [plan sha256, 3]).
5. **검증** (`verify_multi.py TAG radius chain_width`): verify8d와 동일 로직의 일반화 — 8D 차트 검증 사슬(링 6D 3차 제트), b=0 단면 교차 열거, 최종 6D Krawczyk(+ φ 시프트는 착지 φ/(2π) 반올림으로 자동 산출), S6(K)⊂X, T/2 S-fixed Krawczyk.
6. **정규형·인증서** (`finish_multi.py TAG`): jet→`normalform6d.torsion`(②선형안정 ③비공명 ④3차 Birkhoff twist) → `finish8d.build_certificate`로 4단계 판정·인증서.

**새 궤도의 검증 파라미터**: `radius=1e-29`, `chain_width=1e-22`.
이유: 이 궤도들은 Krawczyk 결함 F의 구간 반지름이 ~1e-34(O₉는 ~1e-48)라 r=1e-33에서는 K/r>1; r을 1e-29로 키우면 K/r ~ 1e-5~2e-4로 통과한다. 또 S6 맵의 미분 증폭(~10³) 때문에 S6(K)⊂X를 만족하려면 r ≥ ~1e-30이 필요하고, 그 r에서 체인 편차는 maxdev ~7e-26(≪1e-22)이라 `chain_width=1e-22`로 한다(체인 유효성 자체는 width 값과 무관; max_link는 인증서에 기록).

**O₄(2.0)·O₂(0.4) 플랜 꼬리 허용도**: O₄(2.0)과 O₂(0.4)는 tol=`1e-34`(`MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan <tag>`)로 재생성했다(나머지 세 궤도는 tol=1e-30 그대로).
- O₄(2.0): tol=1e-30(1751스텝) 캐시로도 `verify_multi` 1단계는 PASS(K/r 4.65e-5)했지만, 조각별 ball 반지름(꼬리 b≤tol의 Cauchy 인플레이트 b/s³, s=2e-5)이 체인에서 ×10¹⁴ 증폭되어 3차 jet 반지름이 12.94가 됐고 → 정규형 ④ twist의 detD 구간이 [−27.9, 7.93]으로 0을 품어 FAIL. tol을 1e-34로 낮추자(꼬리 b≤1e-34 → 스텝 h 약 0.79배, 스텝 수 1892) 3차 jet 반지름이 1.55e-3으로 8,350배 줄어 detD=[−9.993, −9.989]로 ④ PASS. tol=1e-30 원 플랜·캐시와 그 FAILED 인증서는 `orbits/o4_m20/attic_tol1e-30/`에 보존(삭제 안 함).
- O₂(0.4): tol=1e-30(1987스텝) 캐시로 `verify_multi` 1단계는 PASS(K/r 4.59e-3, maxdev 5.29e-25, 교차 12, T/2 K/r 1.42e-3)했으나 3차 jet 반지름이 7075.8로 폭발 → S6(K)⊂X False(반지름 4.18e-7, 1.60e-17도 큼), `finish_multi` 결과 4_twist FAIL(detD = ±2.35e8); 1·2·3단계는 PASS. tol=1e-34로 재플랜(2125스텝) 후 3차 jet 반지름 0.844, detD=[−86091.04, −78277.81]로 ④ PASS. tol=1e-30 원 플랜·캐시·FAILED 인증서는 `orbits/o2_m04/attic_tol1e-30/`에 보존.
(방사형 박스 r을 줄이는 우회는 효과 없음: jet 반지름은 r에 무관하게 동일했고, r≤1e-32에서는 S6(K)⊂X가 깨짐.)

### 2.3 인증 결과 (CERTIFIED 5건)

| 궤도 (m3) | T (정제) | 스텝 | K/r | T/2 K/r | jet 반지름 [d1,d2,d3] | α (3쌍) | s=λ+1/λ | σ | 비공명 갭 (배수/각) | detD |
|---|---|---|---|---|---|---|---|---|---|---|
| **O_2(0.6)** | 4.6334543177709992 | 655 | 1.90e-4 | 6.13e-6 | 2.18e-19, 2.16e-11, 1.36e-3 | 0.23852, 0.14003, 0.020480 | 0.1441, 1.2746, 1.9835 | (−,−,+) | 0.1286 / 0.02048 | [−38.81, −38.77] |
| **O_2(1.4)** | 8.5667465680673303 | 1216 | 6.79e-5 | 2.38e-5 | 4.64e-19, 4.67e-11, 3.06e-3 | 0.18547, 0.15748, 0.032907 | 0.7889, 1.0982, 1.9574 | (−,−,−) | 0.0309 / 0.00492 | [−7.147, −7.105] |
| **O_2(1.6)** | 9.3250304440472319 | 1236 | 1.22e-5 | 2.71e-6 | 2.28e-19, 6.42e-12, 1.53e-4 | 0.42327, 0.22780, 0.090807 | −1.772, 0.2781, 1.6832 | (−,−,−) | 0.0871 / 0.01386 | [−189.71, −189.69] |
| **O_4(2.0)** | 10.8464117480470774 | 1892 | 6.03e-10 | 2.41e-10 | 7.43e-22, 1.31e-12, 1.55e-3 | 0.35484, 0.13988, 0.027073 | −1.2242, 1.2760, 1.9711 | (−,−,+) | 0.0663 / 0.01056 | [−9.993, −9.989] |
| **O_2(0.4)** | 12.7323323022587315 | 2125 | 6.45e-8 | 1.70e-8 | 2.03e-21, 5.13e-11, 0.844 | 0.11781, 0.33859, 0.43162 | 1.4766, −1.0567, −1.8182 | (−,+,−) | 0.03662 / 0.005829 | [−86091.04, −78277.81] |
| (참고) O₉(1.0) | 19.65663897945288 | 2868 | 1.31e-13 | 2.15e-5 | 4.70e-25, 1.16e-14, 1.83e-4 | 0.4735, 0.2756, 0.05866 | — | (−,−,+) | 0.0356 / 0.00566 | [−49745.63, −49745.55] |

다섯 궤도 모두 4단계 전부 PASS: `1_existence`(검증 사슬+Krawczyk+reversor+`T/2` 박스) · `2_linear_stability` · `3_nonresonance` · `4_twist` → **verdict = CERTIFIED**.
인증서 전체 데이터(원본과 동일 스키마): `orbits/o2_m06/cert_o2_m06.json`, `orbits/o2_m14/cert_o2_m14.json`, `orbits/o2_m16/cert_o2_m16.json`, `orbits/o4_m20/cert_o4_m20.json`, `orbits/o2_m04/cert_o2_m04.json` (+ `jet_<tag>.json`, `frame.json`, `plan.json`, `refined.json`).

정제 초기조건 (z0, vx, vy, vz, T; 110자리 전체는 각 `orbits/<tag>/refined.json`):
- O₂(0.6): z0=−0.46993838049295338…, vx=0.30326324899322574…, vy=−0.09272546939617307…, vz=−0.15173688104499183…, T=4.63345431777099920…
- O₂(1.4): z0=0.46047111088720184…, vx=0.48716597860403991…, vy=0.24887546347576487…, vz=0.24924451232952882…, T=8.56674656806733032…
- O₂(1.6): z0=−0.57453510917927867…, vx=0.49836646801072278…, vy=−0.33292531109815428…, vz=−0.34611837232403317…, T=9.32503044404723190…
- O₄(2.0): z0=0.35177957751452023…, vx=0.61849595990568930…, vy=0.27834035014793395…, vz=0.23352940651069541…, T=10.84641174804707742…
- O₂(0.4): z0=−0.37881199180187368…, vx=0.24030529113345814…, vy=0.03684092383079013…, vz=−0.09364092746972371…, T=12.73233230225873151…

### 2.4 독립 ① 이중 검증 (`indep_3d_multi.py`, 235비트 고정소수점)

각 궤도의 독립 세분 플랜 `plan_indep.json`(원 플랜에서 점별 Lipschitz 추정 h·‖Df‖∞ > 4인 스텝을 2^k 등분)으로 생성한 독립 캐시(`indep3d.p*.jsonl`)에 대해 `indep_3d_multi.py` 가 독립 ① 단계(사슬+교차+Krawczyk+T/2 S-fixed 박스+reversor S6(K)⊂X)를 다시 증명. 결과 `orbits/<tag>/independent1.json`, 각 인증서 `stages.1_existence.independent_verifier`에 기록(verdict PASS), `hashes`에 independent1.json·plan_indep.json 추가.

| 궤도 | plan_indep 스텝 | 교차 | K/r | DΦ−I | T/2 K/r | peak 편차 | S6(K)⊂X |
|---|---|---|---|---|---|---|---|
| **O_2(0.6)** | 991 | 4 | 2.67e-5 | 5.73 | 1.45e-6 | 6.68e-26 | ✓ |
| **O_2(1.4)** | 2360 | 8 | 9.20e-6 | 3.91 | 3.19e-6 | 1.38e-25 | ✓ |
| **O_2(1.6)** | 1692 | 8 | 3.76e-5 | 7.39 | 7.80e-6 | 5.01e-26 | ✓ |
| **O_4(2.0)** | 5628 | 12 | 1.96e-15 | 3.84 | 3.21e-14 | 8.09e-25 | ✓ |
| **O_2(0.4)** | 4473 | 12 | 1.32e-7 | 32.42 | 4.66e-8 | 5.28e-25 | ✓ |

설정(공통): `--width 1e-22 --eps 1e-24`(Gronwall 튜브는 표준 exp(L) 인자), box radius는 jet의 X(중심±1e-29), ORDER=56, BITS=235, workers=1, φ 시프트는 jet에서 자동(5개 궤도 모두 shift_final_n=0, shift_half_n=0).
O₄(2.0) 독립 실행: `python3 make_indep_plan.py o4_m20 4.0`(1892→5628스텝, 478스텝 세분) → `python3 indep_3d_multi.py 1 --dir orbits/o4_m20 --plan orbits/o4_m20/plan_indep.json --width 1e-22 --eps 1e-24 --budget 280` 반복 → prove 103.5s, `Independent 3D O4(2.0) stage-1 check passed`.
O₂(0.4) 독립 실행: `python3 make_indep_plan.py o2_m04 4.0`(2125→4473스텝, 314스텝 세분; 체크포인트 `plan_indep_ckpt.json` k=1681에서 이어 완료) → `python3 indep_3d_multi.py 1 --dir orbits/o2_m04 --plan orbits/o2_m04/plan_indep.json --width 1e-22 --eps 1e-24 --budget 285` 반복(4473스텝) → prove 12.1s(총 15.8s), `Independent 3D O2(0.4) stage-1 check passed: 4473 steps, 12 crossings, K/r 1.32e-7, DPhi-I 32.42, half K/r 4.66e-8, peak 5.28e-25` → `record_independent_multi.record('o2_m04')`로 인증서에 기록.

### 2.5 미완/후속
- `O4(2.0)` (m3=2.0, T=10.846): **완료(4단계 CERTIFIED + 독립 ① PASS)** — tol=1e-34 재플랜(1892스텝)·캐시 재빌드(workers=1)·verify(K/r 6.03e-10)·finish(detD [−9.993, −9.989])·독립 ①(5628스텝). tol=1e-30 원 플랜·캐시는 `orbits/o4_m20/attic_tol1e-30/`에 보존.
- `O2(0.4)` (m3=0.4, T=12.732): **완료(4단계 CERTIFIED + 독립 ① PASS)** — tol=1e-34 재플랜(2125스텝)·캐시 재빌드(workers=1, `cache.p0~p2.jsonl`)·verify(K/r 6.45e-8, T/2 K/r 1.70e-8, jet 반지름 [2.03e-21, 5.13e-11, 0.844])·finish(detD [−86091.04, −78277.81])·독립 ①(`plan_indep.json` 4473스텝, K/r 1.32e-7, T/2 K/r 4.66e-8). tol=1e-30 원 플랜·캐시·FAILED 인증서는 `orbits/o2_m04/attic_tol1e-30/`에 보존.
- 남은 미착수 후보 없음(스크리닝 15행 중 인증 6, 제외 9). 단, 2026-12-21 확장 스크리닝(T≥15)과 재선별로 **O₁(1.5)**(§2.6.2), 같은 15행 중 제외 9에 있던 **O₇(1.9)**(§2.6.3), 확장 스크리닝의 **O₂₁(0.7)**(§2.6.5)과 **O₃₆(0.9)**(§2.6.6)을 추가 인증 완료해 C 엔진 인증은 9개 궤도, 독립 ① 통과는 10개 궤도(O₉ 포함)다.
- **O₃₆(0.9) (`o36_m09`) — 완료(§2.6.6)**: 확장 스크리닝 4행(O₁·O₉·O₂₁·O₃₆) 중 마지막 1행. 2026-12-21 정제(|F| 1.910e-77)·프레임·`MULTI_PLAN_TOL=1e-34` 플랜 4,694스텝·C 캐시 4,694/4,694·`verify_multi.py` PASS·`finish_multi.py` 4단계 **CERTIFIED**·독립 ① 세분 플랜 7,316스텝·독립 ① PASS·`record_independent_multi.record('o36_m09')` 완료. `paper3_3d_unequal/` 10궤도 반영 및 `verify_tables.py`·`reproduce_and_audit.py`·Tectonic 컴파일까지 통과했다.

### 2.6 확장 스크리닝(T≥15) 및 추가 패밀리 O₁(1.5)

#### 2.6.1 카탈로그 확장 스크리닝 (`screen_ext_probe.py`, `screen_ext_full.py`)

기존 스크리닝은 T<15만 보았으므로(§2.1: S 40개 중 half-hit 15개), 같은 Li & Liao (2025) 카탈로그 `data/initial-condition-of-3D-periodic-orbits.txt`에서 **T∈[15,40)** 선형안정(S) 궤도 143개를 추가 점검했다.
- 1차: T/2 환원-좌표 복귀(half-period Fix(S) 조건, `screen_half.probe` — dq<1e-5, dp<1e-4, dMrel<1e-5) → **33개 통과** (`screen_ext_probe_15_40.json`).
- 2차: 33개 전부에 대해 12×12 Jacobi 모노드로미(DOP853 rtol 1e-12)·Floquet α·3타원쌍 여부·비공명 갭(|k|₁≤4)·r_min·최적 구면 캡 f3/cmin 계산 (`screen_ext_candidates.json`).

| 후보 | 태그 | T | α (3쌍) | 비공명 갭(각도 / 배수) | r_min | cmin | 비고 |
|---|---|---|---|---|---|---|---|
| **O₁(1.5)** | `o1_m15` | 17.859 | 0.10625, 0.38794, 0.42141 | 0.01162 / 0.07299 | 0.1261 | 0.303 | **CERTIFIED** (§2.6.2), 신규 패밀리 O₁ |
| **O₇(1.9)** | `o7_m19` | 10.607 | 0.01949, 0.11018, 0.42270 | 0.01949 / 0.1224 | 0.0446 | 0.177 | 기존 15행 중 r_min≤0.045로 제외됐던 것. **CERTIFIED** (§2.6.3) |
| **O₂₁(0.7)** | `o21_m07` | 21.276 | 0.02102, 0.10835, 0.42448 | 0.02102 / 0.1320 | 0.0606 | 0.158 | 신규, 갭 최고. **CERTIFIED + 독립 ① PASS** (§2.6.5) |
| **O₃₆(0.9)** | `o36_m09` | 31.731 | 0.11337, 0.15940, 0.42533 | 0.006844 / 0.04300 | 0.0984 | 0.229 | 확장 4행 중 마지막, 최장 주기. **CERTIFIED + 독립 ① PASS** (§2.6.6) |
| **O₁₃(0.9)** | `o13_m09` | 19.003 | 0.10547, 0.16034, 0.42221 | 0.00395 / 0.0248 | 0.1223 | 0.265 | 신규, 갭 작음. 미착수(예비) |
| (예비) O₆(1.7) | `o6_m17` | 9.773 | 0.21506, 0.26037, 0.33696 | 0.00382 / 0.0240 | 0.1882 | 0.399 | 기존 15행 제외분. 미착수(예비) |

(참고: O₁₃(0.9)·O₆(1.7)의 갭 0.0038–0.0040은 기존 인증 O₂(1.4)의 0.00492와 같은 자릿수이며, O₇(1.9)의 r_min 0.0446은 기존 인증 O₄(2.0)의 0.0589와 비슷한 근접 조우 규모다. 확장 히트 33개 중 나머지는 비타원(Floquet 배수≠1)·갭 <0.004·r_min <0.05로 제외.)

#### 2.6.2 O₁(1.5) 인증 (`orbits/o1_m15/`)

- **정제** (400-bit Gauss-Newton, workers=1): |F| 6.41e-14 → 4.44e-26 → 1.65e-51 → **2.36e-74** (hist, 4회). z0=0.518316175966083879…, vx=0.495449968045626215…, vy=0.290716837975750495…, vz=0.296357300952042315…, T=17.858998670353458952…, E=−1.564519529474739576…, |L|=0.301375432313926393…
- **프레임**: μ=0.311578175985698…, E=−2.305686594485414…, Z*=0.079113199432726… (|Z*|/μ=0.254), |y8*−chart(y0)|=5.665e-59, H8−E=2.489e-60, bdot0=1.3097.
- **플랜** (`tol=1e-30`, width 1e-80, Hmax 1/128): **2,438스텝**.
- **C 캐시 빌드** (`_fast8d`, workers=1): 2,438/2,438스텝, 3개 샤드(`cache.p0~p2.jsonl`). 실측 ~3.2 s/step(원거리 구간 ~2.4 s/step, 근접 구간 ~3.4 s/step).
- **검증** (`verify_multi.py o1_m15 1e-29 1e-22`): 단면 교차 **16회**(내부 15), 최대 사슬 편차 **1.6799e-25**(한도 1e-22), 시간 꼬리 1e-30, 고정 사슬 최소 이격 0.083185; 6D Krawczyk **K/r = 3.9545e-5** (‖DΦ−I‖=1.9351e-18, K⊂X·S6(K)⊂X), **T/2 S-고정 Krawczyk K/r = 3.5514e-5** (스텝 1218, τ=0.0051881, ok), 게재 T 포함(폭 1.870e-27), jet 반지름 **[1.476e-18, 2.370e-10, 0.02697]**.
- **정규형·인증서** (`finish_multi.py o1_m15`): **CERTIFIED** — 4단계 전부 PASS.

| 단계 | 판정 | 핵심 수치 |
|---|---|---|
| 1_existence | PASS | K/r 3.9545e-5, T/2 K/r 3.5514e-5, 16 crossings, maxdev 1.68e-25, tail 1e-30 |
| 2_linear_stability | PASS | α=[0.4214099447229198, 0.3879438634723727, 0.1062463973265136], s=[−1.761080, −1.524428, 1.570662], σ=[−1, −1, +1] |
| 3_nonresonance | PASS | 최소 각도 갭 **0.011619478** (k=(0,−2,−2)), 최소 배수 갭 **0.072991123** (k=(−2,−2,0)), 2차 divisor 최소 0.318662 |
| 4_twist | PASS | detD ∈ **[−99.812354, −98.124089]** (폭 1.6883), twist_ok=True |

- **독립 ① 이중 검증** (`indep_3d_multi.py`, BITS=235, ORDER=56, workers=1, `--width 1e-22 --eps 1e-24`): 독립 세분 플랜 `plan_indep.json` **3,650스텝**(원 2,438 중 250스텝 세분) → **PASS** (`independent1.json`): 교차 16, **K/r 1.2088e-4**, ‖DΦ−I‖=5.8311, T/2 K/r **1.0480e-4**, 사슬 peak 편차 **1.6094e-25**, 수축(결함) 5.5362e-26, S6(K)⊂X True, shift_final_n=0·shift_half_n=0, prove 7.57s(캐시 생성 포함 15.8s). `record_independent_multi.record('o1_m15')`로 인증서 `stages.1_existence.independent_verifier` 및 `hashes`(independent1.json·plan_indep.json 추가) 기록 완료.

#### 2.6.3 O₇(1.9) 인증 (`orbits/o7_m19/`)

- **선별**: O₇(1.9), m3=1.9, T=10.607…, α=[0.01949, 0.11018, 0.42270], 갭 0.01949(각)/0.1224(배수), r_min=0.0446, cmin=0.177. 기존 §2.1의 15행 중 `r_min≤0.045` 컷오프에 1% 못 미쳐 제외됐던 후보.
- **정제** (400-bit Gauss-Newton, workers=1): |F| 3.47e-14 → 3.16e-27 → 6.45e-54 → **1.20e-75**. T=10.607321632949074539…, E=−1.715122454446810…, |L|=0.154779925841485…
- **프레임**: μ=0.145475632552632…, Z*=0.0060818863733 (|Z*|/μ=0.042), |y8*−chart|=7.495e-59, H8−E=2.489e-60, bdot0=1.3061.
- **플랜** (`tol=1e-34`, width 1e-80, Hmax 1/128): **1,971스텝** (`plan.json`, 2026-12-21 02:19 KST).
- **C 캐시 빌드** (`_fast8d`, workers=1): 1,842 → **1,971/1,971스텝** 완료(이어서 2회 실행 +78·+51스텝; `cache.p0.jsonl` 1,000 + `cache.p1.jsonl` 971).
- **검증** (`verify_multi.py o7_m19 1e-29 1e-22`): 단면 교차 **12회**(내부 11), 최대 사슬 편차 **1.4840e-24**(한도 1e-22), 시간 꼬리 1e-34; 6D Krawczyk **K/r = 3.3113e-9** (‖DΦ−I‖=56.76), **T/2 S-고정 Krawczyk K/r = 2.7096e-10** (스텝 985, τ=0.00284758, ok), 게재 T 포함(T−게재값 −5.81e-60), jet 반지름 **[1.660e-21, 1.027e-11, 0.04700]**.
- **정규형·인증서** (`finish_multi.py o7_m19`): **CERTIFIED** — 4단계 전부 PASS.

| 단계 | 판정 | 핵심 수치 |
|---|---|---|
| 1_existence | PASS | K/r 3.3113e-9, T/2 K/r 2.7096e-10, 12 crossings, maxdev 1.484e-24, tail 1e-34 |
| 2_linear_stability | PASS | α=[0.4226965879984189, 0.11018146812912977, 0.019490864106578534], s=[−1.768686, 1.539572, 1.985021], σ=[−1, −1, +1] |
| 3_nonresonance | PASS | 최소 각도 갭 **0.0194908641** (k=(0,0,−1)), 최소 배수 갭 **0.1223881971** (k=(−1,0,0)), 2차 divisor 최소 0.1223881971 |
| 4_twist | PASS | detD ∈ **[−9.578408, −9.500175]** (폭 0.07823), twist_ok=True, uniform_cubic_radius 0.04709 |

- **독립 ① 이중 검증** (`indep_3d_multi.py`, BITS=235, ORDER=56, workers=1, `--width 1e-22 --eps 2e-24`): 독립 세분 플랜 `plan_indep.json` **6,401스텝**(원 1,971 중 588스텝 세분, ltarget 4.0) → **PASS** (`independent1.json`): 교차 12, **K/r 4.0356e-15**, ‖DΦ−I‖=3.2330, T/2 K/r **4.2411e-16** (스텝 3199), 사슬 peak 편차 **1.4457e-24**, tail 2.549e-50, defect 2.940e-51, gain_max 77,035, K⊂X·S6(K)⊂X True, shift_final_n=0·shift_half_n=0, prove 17.2s. `record_independent_multi.record('o7_m19')`로 인증서 `stages.1_existence.independent_verifier` 및 `hashes` 기록 완료.
- **eps 주의**: 종전 관행 `--eps 1e-24`로는 a posteriori 사슬 peak가 **1.0051e-24**로 한도 1e-24를 0.5% 초과(k=4488)해 `chain eps` 체크에서 실패(직전 오비트 peak: O₁ 1.61e-25, O₂ 5.28e-25, O₄ 8.09e-25). eps는 `path()`의 로컬 Gronwall 튜브 초기 섭동 한도라 캐시 헤더에 포함되므로, eps=1e-24 캐시를 `orbits/o7_m19/attic_indep_eps1e-24/`에 보존하고 **eps=2e-24**(=폭 1e-22의 1/50)로 재생성 → PASS. 인증서에는 chain_tolerance=2e-24, chain_width_claim=1e-22로 기록.

#### 2.6.4 O₇(1.9) 이어서 완주한 이력 (2026-12-21 04:00–08:05 KST)

- 03:50 첫 6시간 한도 종료 시점의 체크포인트: 1,842/1,971스텝(`cache.p0.jsonl` 1,000 + `cache.p1.jsonl` 842), `refined.json`·`frame.json`·`plan.json`(tol=1e-34, 1,971스텝) 저장 상태.
- 이어서 실행: `build o7_m19 290 1` ×2(+78·+51 → 1,971/1,971) → `verify_multi.py o7_m19 1e-29 1e-22` PASS → `finish_multi.py o7_m19` CERTIFIED → `make_indep_plan.py o7_m19 4.0` 6,401스텝(588스텝 세분, `plan_indep_ckpt.json`로 7회 이어 완료) → `indep_3d_multi.py`(eps=1e-24 캐시 18회 예산 실행으로 6,401스텝 완주 후 `chain eps` 실패 → eps=2e-24로 24회 예산 실행해 캐시 6,401스텝 재생성) → PASS → `record_independent_multi.record('o7_m19')`.

#### 2.6.5 O₂₁(0.7) 인증 (`orbits/o21_m07/`, 2026-12-21 15:55 KST 완료)

- 선별: O₂₁(0.7), m3=0.7, T=21.276…, α=[0.02102, 0.10835, 0.42448], 갭 0.02102(각)/0.1320(배수), r_min=0.0606, cmin=0.158. 확장 스크리닝 33개 중 최고 갭.
- **정제** (400-bit Gauss-Newton, workers=1; `refine_resume.py`로 1회 반복=6평가(≈330s)를 여러 실행에 나눠 체크포인트): |F| 1.916e-15 → 4.735e-29 → 2.031e-57 → **1.114e-77** (hist, 4회). z0=−0.36067274720051199468…, vx=0.33090277143811751619…, vy=−0.09545703827717315601…, vz=−0.12416022961984786128…, T=21.275730804720631812…, E=−1.763229563406055478…, |L|=0.112274385482665510…
- **프레임**: μ=0.069527…, E=−1.344053…, Z*=0.002104208 (|Z*|/μ=0.030), |y8*−chart(y0)|=9.648e-59, H8−E=1.245e-60, bdot0=1.3211.
- **플랜** (`MULTI_PLAN_TOL=1e-34`, width 1e-80, Hmax 1/128): **3,504스텝** (`plan.json`, 2026-12-21 09:27 KST, 13회 예산 실행; 근접 조우 구간에서 h≈0.001–0.002).
- **C 캐시 빌드(workers=1)**: 438스텝에서 이어 12:59 KST까지 `build o21_m07 255 1` 반복 실행 → **3,504 / 3,504스텝 완료** (`cache.p0–p3.jsonl`, 2026-12-21 12:59 KST; 실측 평균 ~3.6 s/step).
- **검증** (`verify_multi.py o21_m07 1e-29 1e-22`): 단면 교차 **20회**(내부 19), 최대 사슬 편차 **7.8368e-25**(한도 1e-22), 시간 꼬리 1e-34; 6D Krawczyk **K/r = 3.5243e-8** (‖DΦ−I‖=111.39), **T/2 S-고정 Krawczyk K/r = 1.6945e-8** (스텝 1751, τ=0.00460631, shift_n=0·shift_final_n=0), jet 반지름 **[1.479e-21, 1.0955e-11, 0.06177]**.
- **정규형·인증서** (`finish_multi.py o21_m07`, 2026-12-21 13:10 KST): **CERTIFIED** — 4단계 전부 PASS. α=[0.42447798295…, 0.10834569983…, 0.02101685822…], 비공명 최소 배수 간격 0.1319569·최소 각도 간격 0.02101686, detD∈[−258.51, −251.64](폭 6.86), symmetry_gap [1.83e-3, 1.18e-4, 1.37e-3], uniform_cubic_radius 0.0699070. 인증서 `orbits/o21_m07/cert_o21_m07.json`.
- **독립 ① 세분 플랜** (`make_indep_plan.py o21_m07 4.0`, 11회 분할 실행, 2026-12-21 13:59 KST 완료): `plan_indep.json` **8,056스텝**(원 3,504 중 630스텝 세분, ltarget 4.0).
- **독립 ① 캐시 빌드 완주** (`indep_3d_multi.py 1 --dir orbits/o21_m07 --plan orbits/o21_m07/plan_indep.json --width 1e-22 --eps 2e-24 --budget 280`, workers=1; 캐시 헤더 eps=2e-24 고정): 5,642스텝에서 이어 15:20–15:55 KST 예산 실행 8회(5,979 → 6,327 → 6,671 → 7,016 → 7,348 → 7,692 → 8,024 → **8,056 / 8,056스텝** 완주; `indep3d.p0–p7.jsonl` 1,000줄씩 + `indep3d.p8.jsonl` 56줄; 실측 ~0.78–0.87 s/step).
- **독립 ① 판정 PASS** (`orbits/o21_m07/independent1.json`, verdict `PASS`): 교차 **20회**(내부 19), 6D Krawczyk **K/r = 5.3265e-10**, ‖DΦ−I‖=3.7282, **T/2 S-고정 Krawczyk K/r = 3.0037e-10** (스텝 4013, τ=0.00460631, ok), 사슬 peak 편차 **7.6907e-25** (한도 eps=2e-24 이하; 종전 관행 1e-24도 이하), 수축(결함) 2.9364e-25, tail 5.346e-45, defect_max 1.869e-47, gain_max 457, box radius 1e-29, **chain_tolerance = 2e-24**, chain_width_claim = 1e-22, shift_final_n=0·shift_half_n=0, K⊂X·S6(K)⊂X·period_inside_claim True, selftest 3.464e-59, prove 21.2s(총 49.1s).
- **기록**: `python3 -c "import record_independent_multi as R; R.record('o21_m07')"` 실행 → 인증서 `orbits/o21_m07/cert_o21_m07.json`의 `stages.1_existence.independent_verifier` 및 `hashes`(independent1.json sha256 `0549e57c…`, plan_indep.json `24b455ec…`; 총 7개 해시) 갱신, verdict `CERTIFIED` 유지(4단계 PASS).
- **eps 주의(결과)**: O₇에서 peak 사슬 편차가 1e-24를 0.5% 넘었던 이력 때문에 O₂₁은 처음부터 `--eps 2e-24`로 캐시를 만들었고, 실제 peak는 **7.69e-25**로 2e-24는 물론 1e-24 아래여서 `chain eps` 체크를 eps 변경 없이 그대로 통과했다(캐시 재생성 없음).

#### 2.6.6 O₃₆(0.9) 인증 (`orbits/o36_m09/`, 2026-12-21 완료)

- **후보 데이터**: O₃₆(0.9), 카탈로그 idx 36 / m3=0.9, `O_{36}(0.9) 4.60214683345301e-01 3.80183917927023e-01 1.55936039952821e-01 1.89547037896283e-01 3.17310866695407e+01 S` (S). `screen_ext_candidates.json` 행: α=[0.1133745141, 0.1593985850, 0.4253280947], 비공명 갭 0.006843589(각) / 0.0429962(배수, kbest=(−1,−2,1)), r_min=0.0983771, cmin=0.228708, f3=[−6.7487224177422e-07, 2.08569034664234e-10, −0.999999999999772], nrest=3, elliptic=True. 확장 스크리닝 4행(O₁·O₉·O₂₁·O₃₆, paper3 §5.1) 중 마지막 행이며 최장 주기(T=31.731).
- **등재**: `make_registry_ext.py`에 (`o36_m09`, 36, 0.9, ext) 추가·실행 → `orbits/registry.json`에 `o36_m09` 등재(기존 항목 불변, 총 12태그).
- **정제** (400-bit Gauss-Newton, `refine_resume.py o36_m09 286 10`, workers=1): |F| 4.7235e-14 → 5.9620e-29 → 5.5279e-56 → **1.9100e-77** (hist, 4회; 평가당 ~65–71 s, 총 ~27분). z0=0.460214683345301165803868248804…, vx=0.380183917927023418596237760309…, vy=0.155936039952821344935428834418…, vz=0.189547037896283354988003755040…, T=31.7310866695406914152375993610…, E=−1.695120802581440330376473551148…, |L|=0.154544253905759747680827068287…, Lz≈+1.8e-79.
- **프레임**: μ=0.146460640930314…, E=−1.555130328365120…, Z*=−0.0291615361259… (|Z|/μ=0.199), |y8*−chart(y0)|=4.638e-59, H8−E=0.0, bdot0=1.31227.
- **플랜** (`MULTI_PLAN_TOL=1e-34`, width 1e-80, Hmax=1/128): **4,694스텝** (`plan.json`, 2026-12-21 17:19 KST; 평균 ~0.64 s/step). `plan.json` sha256 `61437914d27858071f382822c0e0dd9a8109bd2dbffde58da8805f478c6b0034`.
- **C 캐시 빌드** (`_fast8d`, workers=1, `build o36_m09 284 1` 반복, 실측 ~3.2–3.4 s/step): 21:26 KST 4,319스텝에서 이어 21:49 KST **4,694 / 4,694스텝 완료** (`cache.p0–p3.jsonl` 각 1,000줄 + `cache.p4.jsonl` 694줄; 헤더 `[plan sha256, 3]` 일치).
- **검증 PASS** (`verify_multi.py o36_m09 1e-29 1e-22`, 21:51 KST): 단면 교차 **28회**(내부 27), 최대 사슬 편차 **4.3498e-25**(한도 1e-22), 시간 꼬리 1e-34; 6D Krawczyk **K/r = 5.4995e-9** (‖DΦ−I‖=1.198e-21), **T/2 S-고정 Krawczyk K/r = 1.7847e-9** (스텝 2346, τ=0.00511263), jet 반지름 **[1.0119e-21, 1.6705e-12, 1.9749e-3]**.
- **정규형·인증서** (`finish_multi.py o36_m09`, 21:51 KST): **CERTIFIED** — 4단계 전부 PASS. α=[0.42532809484…, 0.15939858503…, 0.11337451395…], s=[−1.78388104583…, 1.07802701912…, 1.51365192140…], σ=[−1, +1, +1], 비공명 최소 배수 간격 0.0429962·최소 각도 간격 0.00684359, divisor_min 0.0631655, detD∈[−994.3137, −994.1522](폭 0.16149), uniform_cubic_radius 0.25172. 인증서 `orbits/o36_m09/cert_o36_m09.json` (봉투 4단계 PASS, 봉투 1의 `independent_verifier` 포함).
- **독립 ① 세분 플랜** (`make_indep_plan.py o36_m09 4.0`, 6회 분할 실행, 22:19 KST 완료): `plan_indep.json` **7,316스텝**(원 4,694 중 576스텝 세분, ltarget 4.0).
- **독립 ① 캐시 빌드 완주** (`indep_3d_multi.py 1 --dir orbits/o36_m09 --plan orbits/o36_m09/plan_indep.json --width 1e-22 --eps 2e-24 --budget 280`, workers=1; 캐시 헤더 eps=2e-24 고정): 예산 실행 17회(443 → … → 7,227 → **7,316 / 7,316스텝**, 22:20–23:36 KST 완주; `indep3d.p0–p6.jsonl` 1,000줄씩 + `indep3d.p7.jsonl` 316줄; 실측 ~0.63–0.71 s/step).
- **독립 ① 판정 PASS** (`orbits/o36_m09/independent1.json`, verdict `PASS`): 교차 **28회**(내부 27), 6D Krawczyk **K/r = 5.1233e-9**, ‖DΦ−I‖=8.1568, **T/2 S-고정 Krawczyk K/r = 1.6873e-9** (스텝 3658, ok), 사슬 peak 편차 **4.2438e-25** (한도 eps=2e-24·종전 1e-24 모두 이하), 수축(결함) 1.0183e-25, tail 1.663e-43, defect_max 2.917e-46, gain_max 769, box radius 1e-29, **chain_tolerance = 2e-24**, chain_width_claim = 1e-22, shift_final_n=0·shift_half_n=0, K⊂X·S6(K)⊂X·period_inside_claim True, selftest 4.061e-59, prove 13.7s(총 68.7s).
- **기록**: `python3 -c "import record_independent_multi as R; R.record('o36_m09')"` 실행(23:36 KST) → 인증서 `orbits/o36_m09/cert_o36_m09.json`의 `stages.1_existence.independent_verifier` 및 `hashes`(independent1.json·plan_indep.json 포함 7개 해시) 갱신, verdict `CERTIFIED` 유지(4단계 PASS).
- **paper3 반영**: `three-body-kam/paper3_3d_unequal/`를 10궤도 완전체로 갱신 — `build_tables.py`에 `Othreesix*` 매크로 추가, `main.tex` 제목·초록·표·§5.1·§5.5·§6·한계·결론 갱신, Tectonic 0.17.0 컴파일(29쪽·14표·초록 233 TeX/244 PDF 단어·warning 0), `verify_tables.py` PASS(2,391검사·0 failures·580세포), `reproduce_and_audit.py` AUDIT PASS(26/26·68해시 파일·38별칭쌍·독립 ① 10/10·총 43,435스텝), `data/SHA256SUMS` 29파일 재생성.

---

## 3. 재현 명령

```bash
cd three-body-kam/expansion_3d_unequal/three_d_c_engine
python3 build_fast8d.py                                   # _fast8d.cpython-312-*.so 빌드
# (O₉ 10스텝 대조)
cd ../three_d_pilot && PYTHONDONTWRITEBYTECODE=1 python3 ../three_d_c_engine/compare_steps.py 10
# (새 궤도: 이미 산출물 있음. 처음부터 하려면)
cd ../three_d_c_engine
python3 multi_pipeline.py refine o2_m06                   # 400비트 정제
python3 multi_pipeline.py frame  o2_m06                   # 프레임
python3 multi_pipeline.py plan   o2_m06 260               # 완료될 때까지 반복
python3 multi_pipeline.py build  o2_m06 260               # 완료될 때까지 반복 (2 workers)
python3 verify_multi.py o2_m06 1e-29 1e-22                # 검증 사슬+Krawczyk+jet
python3 finish_multi.py o2_m06                            # 정규형+인증서
# (O₄(2.0): tol=1e-34 플랜→캐시→검증→정규형→독립 ① 이중 검증)
MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan o4_m20 260    # 완료될 때까지 반복 (1892스텝)
python3 multi_pipeline.py build o4_m20 280 1                      # workers=1 유지, 완료될 때까지 반복
python3 verify_multi.py o4_m20 1e-29 1e-22
python3 finish_multi.py o4_m20
python3 make_indep_plan.py o4_m20 4.0                            # plan_indep.json (5628스텝)
python3 indep_3d_multi.py 1 --dir orbits/o4_m20 --plan orbits/o4_m20/plan_indep.json --width 1e-22 --eps 1e-24 --budget 280  # 반복
python3 -c "import record_independent_multi as R; R.record('o4_m20')"   # 인증서에 독립 ① 기록
# (O₂(0.4): tol=1e-34 플랜→캐시→검증→정규형→독립 ① 이중 검증)
MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan o2_m04 280    # 완료될 때까지 반복 (2125스텝)
python3 multi_pipeline.py build o2_m04 280 1                      # workers=1 유지, 완료될 때까지 반복
python3 verify_multi.py o2_m04 1e-29 1e-22
python3 finish_multi.py o2_m04
python3 make_indep_plan.py o2_m04 4.0                            # plan_indep.json (4473스텝)
python3 indep_3d_multi.py 1 --dir orbits/o2_m04 --plan orbits/o2_m04/plan_indep.json --width 1e-22 --eps 1e-24 --budget 285  # 반복
python3 -c "import record_independent_multi as R; R.record('o2_m04')"   # 인증서에 독립 ① 기록
# (O₉ 전수 회귀 결과 비교)
python3 compare_cache.py ../three_d_pilot cache8d orbits/o9 cache
# (확장 스크리닝 T∈[15,40), 후보 선별)
python3 screen_ext_probe.py 15 40 screen_ext_probe_15_40.json 2     # half-period Fix(S) 프로브 143궤도
python3 screen_ext_full.py screen_ext_probe_15_40.json screen_ext_candidates.json 2
python3 make_registry_ext.py                                      # orbits/registry.json에 o1_m15·o7_m19·o21_m07·o13_m09·o6_m17 추가
# (O₁(1.5): 4단계 CERTIFIED + 독립 ① 이중 검증, workers=1)
python3 -c "import multi_pipeline as MP; MP.refine_cmd('o1_m15', iters=10, workers=1)"   # 반복 (|F|<1e-70까지)
python3 multi_pipeline.py frame o1_m15
python3 multi_pipeline.py plan  o1_m15 280                       # 반복 (2,438스텝, tol=1e-30)
python3 multi_pipeline.py build o1_m15 290 1                     # 반복 (workers=1, 2,438스텝)
python3 verify_multi.py o1_m15 1e-29 1e-22
python3 finish_multi.py o1_m15
python3 make_indep_plan.py o1_m15 4.0                            # plan_indep.json (3,650스텝)
python3 indep_3d_multi.py 1 --dir orbits/o1_m15 --plan orbits/o1_m15/plan_indep.json --width 1e-22 --eps 1e-24 --budget 280  # 반복
python3 -c "import record_independent_multi as R; R.record('o1_m15')"
# (O₇(1.9): tol=1e-34 플랜 완료 1,971스텝, 캐시 빌드는 위와 동일 패턴)
python3 -c "import multi_pipeline as MP; MP.refine_cmd('o7_m19', iters=10, workers=1)"
python3 multi_pipeline.py frame o7_m19
MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan o7_m19 280    # 1,971스텝
python3 multi_pipeline.py build o7_m19 290 1                     # workers=1
python3 verify_multi.py o7_m19 1e-29 1e-22
python3 finish_multi.py o7_m19
python3 make_indep_plan.py o7_m19 4.0                        # plan_indep.json (6,401스텝, 588스텝 세분)
python3 indep_3d_multi.py 1 --dir orbits/o7_m19 --plan orbits/o7_m19/plan_indep.json --width 1e-22 --eps 2e-24 --budget 280  # 반복 (peak 1.446e-24 > 1e-24이라 eps=2e-24)
python3 -c "import record_independent_multi as R; R.record('o7_m19')"
# (O₂₁(0.7): 4단계 CERTIFIED + 독립 ① 이중 검증, tol=1e-34 플랜 3,504스텝, workers=1)
python3 refine_resume.py o21_m07 290 10                         # 400비트 정제 (분할 체크포인트; multi_pipeline.refine_cmd와 동일 산술)
python3 multi_pipeline.py frame o21_m07
MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan o21_m07 250  # 반복 (3,504스텝)
python3 multi_pipeline.py build o21_m07 255 1                    # 반복 (workers=1, 3,504스텝 완료: 438 → 3,504)
python3 verify_multi.py o21_m07 1e-29 1e-22                     # PASS: K/r 3.5243e-8, T/2 1.6945e-8, 교차 20, maxdev 7.84e-25
python3 finish_multi.py o21_m07                                  # CERTIFIED (4단계 PASS): detD∈[−258.51,−251.64]
python3 make_indep_plan.py o21_m07 4.0                           # plan_indep.json 8,056스텝 (630스텝 세분, 11회 분할 실행)
python3 indep_3d_multi.py 1 --dir orbits/o21_m07 --plan orbits/o21_m07/plan_indep.json --width 1e-22 --eps 2e-24 --budget 280  # 반복 (8,056스텝 완주; PASS: 20 crossings, K/r 5.3265e-10, T/2 3.0037e-10, peak 7.69e-25)
python3 -c "import record_independent_multi as R; R.record('o21_m07')"  # 독립 ① PASS 기록 (independent_verifier + hashes)
# (O₃₆(0.9): 2026-12-21 완료 — CERTIFIED + 독립 ① PASS, paper3 10궤도 반영)
python3 refine_resume.py o36_m09 286 10                         # 400비트 정제 분할 체크포인트 (|F| 1.910e-77)
python3 multi_pipeline.py frame o36_m09
MULTI_PLAN_TOL=1e-34 python3 multi_pipeline.py plan o36_m09 285  # 반복 (4,694스텝, 0.64 s/step)
python3 multi_pipeline.py build o36_m09 284 1                    # 반복 (workers=1, 4,694스텝 완료)
python3 verify_multi.py o36_m09 1e-29 1e-22                     # PASS: K/r 5.499e-9, T/2 1.785e-9, 교차 28, maxdev 4.35e-25
python3 finish_multi.py o36_m09                                  # CERTIFIED (4단계 PASS): detD∈[−994.32, −994.15]
python3 make_indep_plan.py o36_m09 4.0                           # plan_indep.json 7,316스텝 (576스텝 세분)
python3 indep_3d_multi.py 1 --dir orbits/o36_m09 --plan orbits/o36_m09/plan_indep.json --width 1e-22 --eps 2e-24 --budget 280  # 반복 (7,316스텝 완주; PASS: K/r 5.123e-9, T/2 1.687e-9, peak 4.244e-25)
python3 -c "import record_independent_multi as R; R.record('o36_m09')"  # 독립 ① PASS 기록
```

---

## 4. 파일 목록 (이 폴더)

- 엔진: `_fast8d.c` · `vf8_ext.inc` · `jet8.inc` · `build_fast8d.py` · `fast8d.py` · `local8d_fast.py`
- 마이크로벤치/프로파일: `microbench.c` · `micro2.c` … `micro4.c` · `bench_profile.py` · `bench_tail.py` · `bench_fixed8.py` · `count_ops.py` · `dbg_ext.py` · `dbg3.py`
- 대조/벤치: `test_series_ext.py` · `test_fixed8.py` · `test_piece8.py` · `compare_steps.py` · `compare_cache.py` · `bench_10steps_fast.json` · `bench_4steps_py.json`
- 선별: `screen3d.py` · `screen_half.py` · `select_candidates.py` · `screen15.json` · `half_hits.json` · `candidates.json` · `make_registry.py`
- 다중 궤도 파이프라인: `multi_pipeline.py`(PLAN_TOL 환경변수 `MULTI_PLAN_TOL` 지원) · `refine_resume.py`(정제 분할 체크포인트 래퍼) · `verify_multi.py` · `finish_multi.py` · `indep_3d_multi.py` · `make_indep_plan.py` · `resplit_indep.py` · `record_independent_multi.py`
- 궤도 산출물: `orbits/registry.json`(신규 태그 o1_m15·o7_m19·o21_m07·o13_m09·o6_m17·o36_m09 추가), `orbits/o36_m09/…` (CERTIFIED + 독립 ① PASS: `cert_o36_m09.json`·`jet_o36_m09.json`·`refined.json`·`frame.json`·`plan.json` 4,694스텝(tol=1e-34)·`cache.p0–p4.jsonl` 4,694스텝·`plan_indep.json` 7,316스텝·`independent1.json`·`indep3d.p0–p7.jsonl` 7,316스텝), `orbits/{o2_m06,o2_m14,o2_m16,o2_m04}/…`, `orbits/o9/…` (전수 회귀 캐시·인증서), `orbits/o4_m20/…` (tol=1e-34 캐시·인증서, `attic_tol1e-30/`에 구 tol=1e-30 플랜·캐시·FAILED 인증서 보존), `orbits/o2_m04/…` (tol=1e-34 캐시·인증서·`plan_indep.json`·`independent1.json`, `attic_tol1e-30/`에 구 tol=1e-30 플랜·캐시·FAILED 인증서 보존), `orbits/o1_m15/…` (CERTIFIED + 독립 ① PASS), `orbits/o7_m19/…` (CERTIFIED + 독립 ① PASS; `plan_indep.json`·`independent1.json`·`attic_indep_eps1e-24/`), `orbits/o21_m07/…` (CERTIFIED + 독립 ① PASS: 정제·프레임·tol=1e-34 플랜 3,504스텝·C 캐시 3,504/3,504·`cert_o21_m07.json`(independent_verifier 포함)·`jet_o21_m07.json`·`plan_indep.json` 8,056스텝·`independent1.json`·`indep3d.p0–p8.jsonl` 8,056스텝)
- 확장 스크리닝: `screen_ext_probe.py` · `screen_ext_full.py` · `screen_ext_probe_15_40.json` · `screen_ext_candidates.json` · `make_registry_ext.py`
- `RESULTS_3D_MULTI.md` (이 문서)

※ `three_d_pilot/`·`fast_engine/`은 수정하지 않았다. (pilot 스크립트 중 파일 상대경로를 쓰는 `frame8d.load_frame`은 읽기만 사용.)
