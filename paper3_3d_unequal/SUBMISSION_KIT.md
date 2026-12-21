# 3편(3D 비등질량) 투고 키트 — 심사위원 공격 진단 · 편집장 사전 문의 초안 · 백업 저널 어댑테이션

**상태: 초안 — 발송 금지.** 편집장 문의·커버레터·어느 저널에도 **아직 보내지 않았다**. 실제 발송과 투고는 사용자 승인 뒤에만 한다.
작성: 2026-12-21 (KST, 10궤도 갱신) · 대상 원고: `three-body-kam/paper3_3d_unequal/main.tex` (29쪽, Tectonic 0.17.0 0 error / 0 warning / 0 overfull / 0 underfull, 14표, 초록 244단어 PDF 추출·233단어 TeX 원문)
수치 기준: 4단계 `CERTIFIED` **10궤도** — 파일럿 `O9(1.0)` + C 엔진 `O2(0.6)`·`O2(1.4)`·`O2(1.6)`·`O4(2.0)`·`O2(0.4)`·`O1(1.5)`·`O7(1.9)`·`O21(0.7)`·`O36(0.9)`. 독립 235-bit ① 검증 **10/10** PASS(`O7(1.9)`·`O21(0.7)`·`O36(0.9)`은 local tube tolerance `2e-24`). 후보 15(40 안정 행 중 반주기 복귀 15) = 인증 **6** + 제외 **9** + 대기 0; 확장 스크리닝 T∈[15,40) 143 안정 행 → 반주기 히트 33 → 임계 통과 4(`O1(1.5)`·`O9(1.0)`·`O21(0.7)`·`O36(0.9)` 모두 인증). 전 단계 수치는 `data/summary_*.json`, 인증서 JSON, `data/audit_report.txt`에서만 인용.

관련 문서: `three-body-kam/SCI_ACCEPTANCE_PLAYBOOK.md`(저널 사실·사다리, 2026-12-20 확인), 같은 시리즈 1편 `arxiv_paper/v2/SUBMISSION_KIT.md`(구성 참고), `README.txt`, `data/verification_report.txt`, `data/audit_report.txt`.

---

## 1. 심사위원이 공격할 만한 약점 정밀 진단 (12개)과 대응·원고 반영 위치

각 항목: **예상 공격 → 근거/대응 → 원고 위치.** 표 번호는 현재 컴파일된 `main.pdf` 기준(1.1절 신설·정적 표 2개·`tab_excl` 추가로 기존 표 번호가 3~14로 밀렸다).

| # | 예상 공격 (심사위원) | 대응과 근거 | 원고 위치 |
|---|---|---|---|
| 1 | **"3D 문헌 대비 새로울 게 없다. 궤도는 Li–Liao(2026) 카탈로그에 이미 있고, 선형안정성도 인쇄돼 있다."** | 동의한다. Li–Liao 2026은 10,059개 공간 궤도의 15자리 수치 카탈로그와 S/U 플래그만 주며 구간 인클로저는 없다. 이 논문은 그중 9행에 **네 단계 구간 인증서**(6D Krawczyk, 타원 쌍 3개, 4차 이하 비공명 128 벡터, 3×3 3차 Birkhoff twist `det D` 구간이 0 배제)와 독립 235-bit ① 검증을 준다. 선행연구 대비 위치는 새 **Table 2**(`tab:prior`)가 한눈에 보여 준다. "세계 최초/동료심사 통과" 같은 표현은 쓰지 않고 "인용된 선행연구 중 공간 궤도에 대한 구간 인클로저는 없다"로만 대비한다. | §1.1 (`tab:barrier`, Table 1), §1 (`tab:prior`, Table 2), §5.2, §8 한계 4 |
| 2 | **"3D 6D Krawczyk는 8D 차트·SO(3) 축약이 실제 12D 문제와 같은지 확인했나? 차트가 틀리면 전부 무의미하다."** | 이중 교차검증을 제공한다: (a) 이중정밀도 9개 난수 공간 상태에서 8D 차트 도함수 vs 환원 벡터장 최대 상대오차 `5.03e-15`, T=0.5 궤적 위치편차 `3.60e-14`, 속도 `3.84e-14`, 에너지·각운동량 `8.11e-14`; (b) 400비트 4개 상태에서 항등식 잔차 `2.2e-98`, `|H−E|≤5.5e-34`, `| |M|−|L| |≤2.4e-33`; (c) O9(1.0)에서 8D 차트 흐름이 400-bit 사격법 궤도를 재현하고 6×6 유한차분 모노드로미의 심플렉틱 잔차 `3.16e-15`, `|det−1|≤8.74e-16`; (d) 독립 검증기는 생산자 코드를 import하지 않고 정준 기울기 `J8∇H8`으로 장을 따로 유도해 생산자와 값이 `4.80e-57`까지 일치. | §2.6 (`sec:xcheck`), §6.1 (`sec:indep-program`), Table 13 부근 서술 |
| 3 | **"3×3 twist `det D`는 어떻게 3D에서 뚫었나? 구간이 둥글거나 조건수가 나쁘면? `O4(2.0)` tol 실패는 방법론 불안정 아닌가."** | 10궤도 모두 `det D` 구간이 0을 배제하며 `det D ∈ [−86,091.1, −7.105]`, 최대 상대폭 `9.51e-2`(Table 6, `O2(0.4)`). 대칭 갭 ≤`2.01e-1`, 균일 3차 반지름 ≤`1.61e-1`. `O4(2.0)`은 tol `10⁻³⁰`에서 1단계 PASS(`K/r=4.650e-5`)지만 `ρ₃=12.94`, `det D=[−27.912, 7.930]`로 0을 포함(FAIL) → tol `10⁻³⁴` 재계획(1892스텝)에서 `ρ₃=1.549e-3`으로 **8,352배** 줄어 `det D=[−9.99283, −9.98899]`로 PASS. `O2(0.4)`도 tol `10⁻³⁰`(1987스텝)에서 `ρ₃=7075.8`로 `S6(K)⊂X`가 깨지고 `det D=[−2.341e8, 2.340e8]`로 FAIL → tol `10⁻³⁴`(2125스텝)에서 `K/r=6.45e-8`, `ρ₃=0.844`, `det D=[−86091.0, −78277.8]`로 PASS. 추가 3궤도: `O1(1.5)`은 tol `10⁻³⁰`(2438스텝, `K/r=3.955e-5`, `ρ₃=2.70e-2`, `det D=[−99.81, −98.12]`), `O7(1.9)`은 처음부터 tol `10⁻³⁴`(1971스텝, `K/r=3.312e-9`, `ρ₃=4.71e-2`, `det D=[−9.578, −9.500]`), `O21(0.7)`은 처음부터 tol `10⁻³⁴`(3504스텝, `K/r=3.525e-8`, `ρ₃=6.18e-2`, `det D=[−258.51, −251.64]`), `O36(0.9)`는 처음부터 tol `10⁻³⁴`(4694스텝, `K/r=5.500e-9`, `ρ₃=1.97e-3`, `det D=[−994.32, −994.15]`)로 PASS. 원인은 Cauchy 인플레 `b/s³`(s=2×10⁻⁵) × 체인 증폭 ~10¹⁴이고, 박스 r 축소는 jet 반지름에 무효(관측 동일)·r≤10⁻³²는 `S6(K)⊂X`를 깬다는 정량 한계까지 적는다. 실패한 플랜·캐시·인증서는 `attic_tol1e-30/`에 보존. **Proposition 6**(`prop:tol`)과 **Proposition 5**(`prop:margins`)가 이를 명시한다. | §3.6 (`eq:D`, `tab:stage4`), §5.3 (`prop:tol`, Table 12), §5.2 (`prop:margins`), 한계 6 |
| 4 | **"후보 15개 중 왜 6개만 인증? 9개는 왜 떨어졌나? 선택 편향 아닌가."** | 40개 짧은 주기 안정 행 → 반주기 복귀 조건 15개(전부 `κ<1`, 최대 0.399). 제외 9개의 정량 원인을 **Proposition 4**(`prop:screen`)와 **Table 11**(`tab:excl`)로 정리: 비공명 gap `<0.004` 8개, `r_min≤0.045` 6개, 둘 다 5개(→ gap만 3, `r_min`만 1). 제외 집합 gap `8.64e-4~6.76e-3`, `r_min 0.0037~0.1882`(gap 실패군 최대 gap `3.82e-3<0.004`, `r_min` 실패군 최대 `r_min 0.0385≤0.045`). 인증 6 후보 중 5개는 두 임계값을 통과(gap ≥`4.92e-3`, `r_min` ≥`0.0589`, `κ∈[0.182, 0.350]`); 여섯 번째 `O7(1.9)`는 `r_min=0.0446`으로 필터를 1% 아래로 지나 제외 목록에 있다가 재선택·인증됐다(gap 0.01949, `κ` 0.1769). 확장 스크리닝(T∈[15,40), 143 안정 행 → 33 반주기 히트 → 33 전수 스크린)에서 두 임계값을 통과한 4행은 `O1(1.5)`(인증), `O9(1.0)`(파일럿), `O21(0.7)`(gap 0.02102, `r_min` 0.0606, `κ` 0.158, 인증), `O36(0.9)`(gap 0.00684, `r_min` 0.0984, `κ` 0.229, 인증)이고 `O13(0.9)`는 gap 0.00395로 임계 아래다. "임계값은 인증 시도 전에 고정한 스크린 필터이지 불가능 선언이 아니다"라고 limit에서 자진 명시. 대기 후보는 없다(`O2(0.4)`는 tol=1e-34 재계획 뒤 인증). | §5.1 (`prop:screen`, Table 10·11), 한계 5 |
| 5 | **"독립 검증이라지만 같은 저자·같은 호스트이고 ①만 재검증했다. ②~④는 단일 구현이다."** | 그대로 인정하고 §6.4와 한계 2에 자진 명시. 독립은 **소스·오차 산술**의 독립: 235-bit 고정소수점 정수 Taylor 모델, 생산자 모듈 무import, 정준 기울기로 장을 따로 유도(값 일치 4.80e-57), 독립 스텝 플랜(991~8,056스텝, 총 43,435) — `h‖Df‖∞>4` 스텝을 2^k 등분(최대 16분할). ① 10/10 PASS: `K, S6(K)`, T/2 상자, 주기; 독립 `K/r` 1.96e-15~1.21e-4, peak 편차 1.18e-28~1.446e-24. `O7(1.9)`은 측정 peak 1.446e-24가 `1e-24` 한도 위라 local Gronwall tube tolerance(기록된 `chain_tolerance`)를 `2e-24`(`chain_width_claim=1e-22`)로 올려 통과했고 `1e-24` 캐시는 `orbits/o7_m19/attic_indep_eps1e-24/`에 보존; `O21(0.7)`은 처음부터 `2e-24`(`chain_width_claim=1e-22`, 측정 peak 7.691e-25)로 캐시를 만들어 통과; 나머지 다중 궤도는 `1e-22`~`1e-24`, 파일럿 O9는 `1e-27`. ②~④는 검증된 3차 jet 위의 순수 Arb 구간 평가지만 독립 재실행은 아니며, 제3자 검증도 없다. | §6.1–6.4 (Table 13), 한계 2 |
| 6 | **"`_fast8d.c` 전사(transcription)가 Python과 다르면? 속도만 빠르고 틀린 엔진 아닌가."** | 식 단위(좌결합 포함) 전사를 하고 디버깅 중 차이 4건을 찾아 고쳐 문서화(이중 부정 `r=sqrt(μ²−z²)`, `dU/db`의 `t2`/`t`, `μ₃bb` 결합순서, jet 풀 상한 400→600). O9(1.0) 2,868스텝 전수 회귀: D 제트 3,762,816 구간 전부 표시자리 일치(중심값 비트 동일, 3,760,358개=99.93% 비트 동일, 최대 반지름 차 2.47e-32), yenc 22,944·dist 2,868 전부 비트 동일, diag는 꼬리 바운드 b의 8자리만 차(최대 중심차 5.78e-48, 상대 1.5e-8). C 캐시로 `verify_multi`/`finish_multi` 재실행이 파일럿 수치를 재현. 단일 연산 `series_ext` arb 3.1×, `fixed8` deg3 2.67×(6.320→2.360s), 스텝 평균 6.04→3.20s=1.89×(최대 2.34×). | §4.1–4.3 (Table 7·8·9) |
| 7 | **"인증한 것은 환원 8D 흐름의 주기 궤도일 뿐, 전체 관성계 12D에서 닫히는지(리프트)는 구간 증명 안 했다."** | 동의하며 초록·한계 1·결론에서 반복 명시. 400-bit 정제 궤도에서 수치적으로만 확인(최종 Newton 잔차 1.07e-78~2.36e-74, 기록된 반주기 Fix(S) 잔차 ≤1.97e-75, closure 상한 ≤5.85e-75)하고, 주기 구간은 정제 주기를 포함(최대 이동 4.71e-36). 공간프레임 각운동량 둘레의 누적 회전(평면 lift angle의 3D 유사물)의 구간 인클로저는 **주요 미해결 단계**로 적는다. | 초록, §1 "What is not claimed", 한계 1, §9 |
| 8 | **"KAM 토러스 존재를 Lyapunov 안정성이나 큰 안정 영역으로 오해하게 썼나."** | 아니다. 초록·§3.7 마지막 문단·한계 3·§9에서 반복 부정: 3-torus는 6D 단면을 분리하지 못하므로 준-궤도 구속·점근 안정성·질량/각운동량 섭동 안정성은 말하지 않는다. 선형 안정성은 Kapela–Simó 기준의 가설이다. | 초록, §3.7, 한계 3, §9 |
| 9 | **"10개 궤도로 일반화? 10,059행 중 40+143행만 봤고 질량은 (1,1,m₃) 격자뿐."** | 한계 4에 그대로 명시: 10,059행 중 S 1,996행, 그중 T<15 40행과 15≤T<40 143행을 스크리닝. 10개는 Li–Liao의 기존 수치 궤도이고 새 궤도가 아니다. 이 논문이 더한 것은 10행의 KAM(twist) 단계와 그 인증서다. | 초록, §5.1, 한계 4 |
| 10 | **"`det D` 상대폭 9.5×10⁻², jet 반지름이 크다. 수치 민감도는? `O4` 실패 인증서는 숨겼나."** | 구간은 정확 유리수 끝점에서 외향 반올림(Table 6, macros), `verify_tables.py`가 PDF 세포 580개·매크로를 JSON과 대조. 대칭 갭 ≤2.01e-1은 0을 포함(대칭화하지 않고 세 열에서 직접 계산). 실패한 `tol=10⁻³⁰` 인증서는 verdict `FAILED`로 그대로 공개(Table 12, `attic_tol1e-30/`, 한계 6; `O2(0.4)` 실패분도 `orbits/o2_m04/attic_tol1e-30/`에 보존). Proposition 5가 10개 인증서 여유(margins)를 한 자리에 모은다. | §3.6, §5.2–5.3 (Table 6·12), 한계 6 |
| 11 | **"재현 가능한가? 수치가 손으로 옮겨 적힌 것 아닌가? 데이터·코드 공개는?"** | 모든 표·매크로를 `scripts/build_tables.py`가 인증서 JSON에서 생성. `scripts/verify_tables.py` 2,391검사 PASS(표 580세포 PDF 대조·매크로·로그; 추가 4궤도 `O1(1.5)`·`O7(1.9)`·`O21(0.7)`·`O36(0.9)`는 인증서 JSON·독립 검증 JSON·요약·표 행과 1:1 대조). 새 **원클릭 감사** `reproduce_and_audit.py`는 인벤토리 10궤도, 인증서 해시 블록 68파일 SHA-256(불일치 0)+별칭 사본 38쌍 바이트 동일+패키지 매니페스트 `data/SHA256SUMS` 29파일, 독립 ① 10/10, Proposition 4–6 수치 재계산, 로그·PDF 정합성(29쪽·14표·초록 244단어·`??` 없음)을 한 번에 검사해 **AUDIT PASS (26/26)**. 데이터 가용성은 로컬 패키지 경로를 적는다. **남은 약점: 공개 저장소(GitHub/Zenodo) DOI·arXiv 번호가 아직 원고에 없다** — 투고 전에 보완. | §7 "One-command audit", 부록 C, `data/audit_report.txt` |
| 12 | **"단독 저자·비전공·소속·ORCID·AI 사용·동료심사 여부는?"** | Statements and Declarations에 competing interests 없음·funding 없음·단독 저자·data availability를 기재; `article` 클래스, 키워드 6개, MSC 2020 37J40/70F07/65G20/37M21, 초록 244단어(CMDA 150–250). 초록·서론·한계 8에 preprint이며 동료심사 전임을 명시. ORCID는 아직 없음(선택, SIADS는 요구 가능). AI 사용은 Springer 정책상 copy editing 범위로 기재 불요로 확인된 상태(12-18) — 원하면 "Software was developed with AI assistance; the author is responsible for all results" 한 줄 추가 가능. | 표제지, Statements and Declarations, 한계 8, §1 |

**정밀 진단 요약(남은 약점 3개):**
1. **공개 아카이브 미비** — 3편 고유의 GitHub/Zenodo DOI·arXiv 번호가 없고 Data availability는 패키지 내부 경로만 가리킨다. 투고 전 공개 저장소를 만들고 DOI를 원고에 넣어야 한다(1편 DOI `10.5281/zenodo.25409785`는 1편 전용이므로 3편 근거로 쓰지 않는다).
2. **②~④ 단일 구현 + ①만 독립** — 1편에는 stage 4의 실심플렉틱 재유도 검증기가 있지만, 3편은 stage 1만 독립 검증기(235-bit)가 있고 ②~④는 같은 3차 jet 위의 단일 정규형 구현이다. 심사에서 요구되면 실심플렉틱 twist 검증기를 6D용으로 추가하는 것이 최선의 보완(작업량 중~대).
3. **관성계 리프트 미인클로저** — 가장 큰 이론적 열린 점. 정직하게 한계 1로 명시했고, 심사위원이 "증명의 핵심"이라고 판단하면 ①의 바깥쪽 방향각 인클로저를 추가하는 논의가 필요하다.

---

## 2. CMDA 편집장 사전 문의(Pre-submission Inquiry) 초안 — **발송 금지**

- 받는 사람: Prof. Alessandra Celletti, Prof. Dimitri Veras — Editors-in-Chief, *Celestial Mechanics and Dynamical Astronomy* (Springer). 저널 페이지에 공개된 편집장 메일 주소는 없으므로, 발송 시에는 저널 페이지의 contact/Editorial Office 안내 또는 새 제출 시스템 **SNAPP**의 문의 경로를 쓴다.
- 보내는 사람: Dongkeun Lee `<cosmospace.inc@gmail.com>`, CosmoSpace Inc., Busan, Republic of Korea
- 제목(안): `Presubmission inquiry: interval-arithmetic KAM certificates for spatial three-body periodic orbits`
- 분량: 아래 본문 **195단어**(인사·서명 포함, 공백 분리 기준; 제목 줄과 이메일 주소 제외). 요구사항 "영문 200단어 이내" 충족.
- 발송 전 확인: ① 3편 공개 저장소 DOI(없으면 만든 뒤), ② arXiv 번호가 생기면 `submit/…` 대신 정식 번호, ③ `SO(3)`·`3×3` 등의 기호는 영문 이메일용으로 `SO(3)`, `3x3`로, ④ `--`는 en/em dash(–, —)로.

### 본문 (영문)

Subject: Presubmission inquiry: interval-arithmetic KAM certificates for spatial three-body periodic orbits

Dear Professors Celletti and Veras,

I am Dongkeun Lee, an independent researcher and the CEO of a small logistics-software company in Busan, Republic of Korea; I am not a mathematician by training. My manuscript is a preprint draft, not yet posted or peer reviewed.

It gives computer-assisted KAM certificates for spatial (three-dimensional) Newtonian three-body periodic orbits with non-zero angular momentum. An SO(3)-reduced eight-dimensional canonical chart, a 17-variable polynomial extended field and a C Taylor engine are combined with a validated Taylor chain; for ten orbits of the Li and Liao (2026) spatial catalogue the manuscript encloses a 6D Krawczyk fixed point with reversor and half-period boxes, three elliptic multiplier pairs, order-4 non-resonance over 128 integer vectors, and the determinant of the 3x3 cubic Birkhoff twist matrix. All ten also pass an independent 235-bit stage-1 verifier. The manuscript states its boundaries: closure in the full inertial frame is verified numerically, not enclosed, and the independence covers stage 1.

Would a manuscript of this scope -- computer-assisted KAM certificates for spatial three-body periodic orbits -- be suitable for formal submission to Celestial Mechanics and Dynamical Astronomy?

Yours sincerely,
Dongkeun Lee
CosmoSpace Inc., Busan, Republic of Korea
cosmospace.inc@gmail.com

> 단어 수 확인: 위 본문을 공백 분리해 세면 195단어(제목·이메일 주소 제외). 1편 키트(`arxiv_paper/v2/SUBMISSION_KIT.md`)의 191단어 문의를 3편 수치(10궤도·6D Krawczyk·128 벡터·3x3 twist·235-bit ① 10/10)로 새로 쓴 판본이다.

### 발송 전 반드시 확인·갱신할 것

1. **공개 저장소 DOI/URL**: 3편 인증서·플랜·캐시·코드(`expansion_3d_unequal/three_d_pilot`, `three_d_c_engine`, `paper3_3d_unequal`)를 GitHub/Zenodo에 올리고 DOI를 Data availability와 문의에 반영. 현재 원고는 로컬 경로만 적혀 있다.
2. **arXiv 번호**: 3편은 아직 arXiv에 없다. 공개하면 번호를 넣고 "already available as a preprint"임을 밝힌다(Springer Nature는 preprint 공개를 prior publication으로 보지 않는다).
3. **초록 단어 수**: 현재 244단어(PDF 추출) / 233단어(TeX 원문)로 CMDA 150–250 충족. 문의 문구를 고쳐도 원고 초록은 건드리지 않는다.
4. **사전 문의는 페널티가 없는 흔한 절차**다. 최악의 답은 "정식 투고해 달라" 또는 무응답. **승인 전에는 절대 보내지 않는다.**

---

## 3. 백업 저널 3곳 어댑테이션 메모 (게재료 0원 구독 트랙 우선)

1순위 *CMDA*가 거절·부적합일 때를 대비한 세 곳. 셋 다 **구독형(무료) 트랙**이 있어 게재료 0원으로 낼 수 있고, 새로 계산할 필요 없이 **포지셔닝·제목·초록·서론 강조점만 바꾸는 어댑테이션**(보통 1–2일)이다. 세부 저널 사실과 출처는 `three-body-kam/SCI_ACCEPTANCE_PLAYBOOK.md` §1.1–1.4에 정리(2026-12-20 확인).

### 백업 A — *Nonlinearity* (IOP Publishing / London Mathematical Society)

- **왜 맞나**: Kapela–Simó 2007·2017, Kapela–Zgliczyński 2003이 모두 이 저널에 실렸다. KAM·컴퓨터 보조 증명·정규형이 주 독자층이고, 이 시리즈 중 **수학적 신규성이 가장 큰 편이 3편**(SO(3)-축약 8D 차트 + 6D Krawczyk + 3×3 twist)이라 궁합이 특히 좋다.
- **출판 모델·비용**: 하이브리드. 구독형 게재료 **0원**(무료). 골드 OA 선택 시 APC £2,655 / €3,050 / $3,665 (+VAT).
- **심사 속도·지수**: IOPscience 표기 제출→첫 결정(심사 전) 중앙값 8일, 심사 후 첫 결정 168일, IF 1.8 (2026-12-20 확인).
- **제목(안)**: `Computer-assisted KAM certificates for spatial three-body periodic orbits: an SO(3)-reduced chart and the cubic 3x3 Birkhoff twist`
- **초록·서론 강조점**:
  - 첫 문단을 "카탈로그 대량 실행"보다 **수학적 장애물**로 시작한다: (a) 12D→8D SO(3) 축약 차트와 동역학적 각운동량 방향 $(Z,\phi)$, (b) 17변수 다항 확장장과 검증된 Cauchy–Gronwall 테일 + 8변수 3차 jet(165 단항식), (c) 6D Krawczyk + 반사자 $S$와 반주기 상자, (d) 3×3 twist `det D`와 잔여 꼬리 경계 Proposition 6.
  - **Table 1**(평면 vs 공간 장벽 대비)을 결과보다 앞에, **Table 2**(선행연구 대비)와 **Proposition 4–6**을 서론 뒤편에 유지. 수학 정리(Theorem 1 Krawczyk, Theorem 2 Kapela–Simó 기준)와 증명 스케치 부록 A를 강조.
  - "journal refs": `KapelaSimo2007`, `KS2017`, `KZ2003`을 서론 인용 문장 첫머리에 크게 배치(이미 인용 중).
- **추가 문장 예시(영문)**: "The contribution is a validated normal-form chart for the spatial three-body problem: the SO(3)-reduced eight-dimensional canonical flow is enclosed by a 6D Krawczyk map and a 3x3 cubic twist determinant, and a measured closure boundary (Propositions 4–6) states exactly where the screen and the tightest orbit stop."
- **덜어낼 것**: Li–Liao 카탈로그 통계·C 엔진 벤치마크 세부·감사 스크립트 설명은 1쪽 줄이고, 수학적 정리·증명 스케치·독립성 논의를 늘린다.
- **형식 체크**: IOP `Nonlinearity` LaTeX(또는 일반 article), 초록 250단어 이내(현재 241 PDF 단어 — 여유 9단어이므로 초록을 늘리지 말 것). "significant contribution to general mathematical or physical understanding" 기준.
- **작업량**: 보통(제목·초록·서론 재배열, 1–2일).

### 백업 B — *SIAM Journal on Applied Dynamical Systems* (SIADS)

- **왜 맞나**: 응용동역학·검증 수치해석·컴퓨터 보조 연구가 주력. 3편의 **알고리즘·파이프라인**(8D 축약 차트, 17변수 확장장, `_fast8d.c` C 엔진 1.89×/step·2,868스텝 회귀, 6D Krawczyk, 235-bit 독립 검증기, 원클릭 감사)이 독립적인 수치해석 기여다.
- **출판 모델·비용**: 구독형(무료) 기본, 선택 하이브리드 OA APC는 출처마다 $2,500~$3,750로 다름(SIAM 페이지 투고 전 확인). SCIE, IF 2.2, SCImago Analysis Q1(2025).
- **심사 속도·형식**: 공식 평균 미공개(제3자: 수개월). 단일 익명. **ORCID를 모든 저자에게 요구할 수 있음**(무료 등록 5분 — 투고 전 준비).
- **제목(안)**: `A validated interval pipeline for KAM twist certificates of spatial three-body periodic orbits: an SO(3)-reduced chart and a C Taylor engine`
- **초록·서론 강조점**:
  - "validated numerical algorithm" 관점: 8D 정준 차트, 17변수 다항 확장장 + Cauchy–Gronwall 테일, 8변수 3차 jet 165 단항식, 6D Krawczyk + 반사자/반주기 상자, 3×3 twist.
  - Table 7–9(엔진 벤치·전수 회귀)·Table 12(`O4(2.0)` tol 스케일링)·Proposition 6을 본문 중심으로. 정리보다 알고리즘·복잡도·비용·재현성을 강조.
  - 독립 검증은 stage 1(235-bit 고정소수점, 43,435스텝)만임을 그대로 쓰고, stage 2–4는 검증된 jet 위의 Arb 평가임을 명시.
- **추가 문장 예시(영문)**: "The pipeline is algorithmically portable: a fixed step plan with per-step interval boxes turns the SO(3)-reduced Hamiltonian flow on a six-dimensional section into a certified return jet, with a C extension that reproduces the Python pilot cache on 3,762,816 intervals and a measured tail-tolerance closure boundary."
- **형식 체크**: SIAM LaTeX(`siads` 스타일), 초록·키워드·MSC, ORCID 등록.
- **작업량**: 보통(제목·초록·서론·표 순서, 1–2일).

### 백업 C — *Communications in Nonlinear Science and Numerical Simulation* (CNSNS, Elsevier)

- **왜 맞나**: 비선형 동역학 + 수치 시뮬레이션. Capiński–Wodka-Cholewa 2022(제한 3체 문제의 NHIM twist 구간 검증) 게재지. "수치 시뮬레이션으로 공명·KAM 안정성을 인증하는 범용 파이프라인" 응용 포지셔닝이면 맞는다.
- **출판 모델·비용**: 하이브리드, 구독형 **무료**, 선택 OA APC 약 $3,620~$3,710.
- **심사 속도·지수**(제3자, 2026-12-20): 제출→첫 결정 9일, 심사 후 첫 결정 79일, 게재 149일; IF 3.8, JCR Q1(SCIE). 단일 익명.
- **제목(안)**: `Interval-validated KAM twist certificates for spatial three-body periodic orbits with a C Taylor engine`
- **초록·서론 강조점**: 응용 수치 알고리즘과 재현성·비용, 10궤도 인증 결과, 후보 스크리닝과 정량 한계(Propositions 4–6). 수학 정리는 외부 기준 인용임을 분명히.
- **작업량**: 보통.

### 세 백업 공통 체크리스트

- [ ] `main.tex` 제목·초록 첫 2문장·서론 강조만 새로 쓰고, 정리·증명·표·수치는 **그대로 유지**(수치 재계산 불필요 — 단, Table 1·2·11·Propositions 4–6은 어느 저널에서도 유지).
- [ ] Statements and Declarations·Data availability·(새로 만든) 공개 저장소 DOI·보존 attic 경로 유지.
- [ ] 새 저널의 투고 형식(클래스 파일, 참고문헌 스타일, 초록 단어 제한, ORCID 요구) 확인.
- [ ] 커버레터에서 "어느 부분이 이 저널 독자에게 새로운가"를 1문단으로.
- [ ] **발송·투고 전 사용자 승인.**
