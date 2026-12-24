# Spatial (3D) three-body KAM certificates — disjoint new Li–Liao orbits (v1.6.0 prep)

작성: 2026-12-25 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.

선행 연구 1줄 비교: Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses*, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 위 연구는 등질량(185행) 공간 3체 궤도 검증·대칭 아크 축소를 다루었고, 본 패키지는 그 185행과 기존 10궤도에 없는 **비등질량(m1=m2=1, m3≠1) Li–Liao 공간 3체 궤도**를 자체 4단계 KAM 파이프라인으로 새로 인증하였다(코드·수치 복사 없음).

## 1. 결과 요약

- 후보 목록: **22개** (`candidate_list_disjoint.json`) — 모두 Li & Liao 10,059행 카탈로그의 선형안정(S) 궤도 중, `OpenPhysics-Bench` 185행(전부 m3=1.0)과 기존 인증 10궤도에 **중복 0건**임을 `assert`로 검증(`duplicate_zero_assert_log.json`).
- 이번 첫 통과 배치: **3개 궤도 `CERTIFIED`** (4단계 전부 PASS + 독립 ① 235-bit 고정소수점 검증기 PASS).

| 궤도 | 태그 | m3 | T | α (3쌍) | 비공명 갭(각도) | r_min | detD | 단계 수 | K/r (producer) | 독립① 단계 | 독립① K/r | 독립① peak |
|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| **O_6(1.7)** | `o6_m17` | 1.7 | 9.7730472004602712 | 0.336957, 0.260373, 0.215057 | 0.003824 | 0.1882 | [-2.32058e+06, -2.32046e+06] | 1268 | 3.668e-06 | 1503 | 3.403e-09 | 3.345e-26 |
| **O_3(1.3)** | `o3_m13` | 1.3 | 8.2240768527855724 | 0.116388, 0.097187, 0.020391 | 0.001189 | 0.0747 | [-8.96493, -7.91507] | 1231 | 1.628e-04 | 2772 | 9.557e-07 | 2.594e-25 |
| **O_2(0.5)** | `o2_m05` | 0.5 | 4.0591878997715843 | 0.307414, 0.064137, 0.000864 | 0.000864 | 0.0385 | [1.25038, 1.51355] | 744 | 4.191e-08 | 2036 | 4.306e-11 | 5.437e-25 |

모든 궤도는 T/2에서 SO(3) 환원 8D 차트의 S-fixed Krawczyk 박스가 성립하는 **m=2 대칭**을 가지며, 이번 배치의 생산자 체인은 보수적으로 전체 주기 `T`를 검증했다(대칭 G 자체는 T/2 Krawczyk으로 엄밀 검증; 축소 T/2 적분 경로는 2단계 과제, 아래 §4).

## 2. 궤도별 실측 시간 및 단축 배수

| 궤도 | 엔진 캐시 빌드 | 워커 | 실효 s/step | plan 단계 | refine | 독립① 캐시 | 독립① s/step | 대칭 m | 단축 경로 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| O_6(1.7) | 1081.2s (Mac mini M4 (arm64, nice -n 10, 3 workers)) | 3 | 0.85 | 495s | 165s | 646s | 0.43 | 2 | 미적용(전체 주기 폴백) |
| O_3(1.3) | 1896.9s (local x86_64 VM (nice -n 10, 2 workers)) | 2 | 1.54 | 920s | 497s | 2440s | 0.88 | 2 | 미적용(전체 주기 폴백) |
| O_2(0.5) | 1646.7s (local x86_64 VM (nice -n 10, 2 workers)) | 2 | 2.21 | 1110s | 291s | 1776s | 0.87 | 2 | 미적용(전체 주기 폴백) |

- `o6_m17`: 초기조건 정제(|F| 5.4e-78) M4, C 엔진 캐시 1,268스텝(3워커, 1,081.2s), 검증 K/r 3.67e-6, T/2 K/r 4.73e-7, 독립① 1,503스텝 K/r 3.40e-9 peak 3.34e-26.
- `o3_m13`: 초기조건 정제(|F| 1.05e-77) 로컬, C 엔진 캐시 1,231스텝(2워커, 1,896.9s), 검증 K/r 1.63e-4, T/2 K/r 7.69e-5, 독립① 2,772스텝 K/r 9.56e-7 peak 2.59e-25.
- `o2_m05`: 초기조건 정제(|F| 6.35e-77) 로컬, tol=1e-34 재플랜 744스텝(2워커, 1,646.7s), 검증 K/r 4.19e-8, T/2 K/r 1.76e-9, 독립① 2,036스텝 K/r 4.31e-11 peak 5.44e-25.

## 3. 중복 0건 증명
- `OpenPhysics-Bench/three-body-stability`의 `liliao_recheck/rows.json` 185행은 전부 Li & Liao 등질량 표(m3=1.0, 1,504행)의 S 행이다(코드 매핑·assert: `duplicate_zero_assert_log.json`).
- 선별 후보 22개는 전부 `m3≠1.0`이므로 185행과 질량비부터 배타적이며, 기존 인증 10궤도의 `(idx,m3)` 쌍과도 겹치지 않는다. 초기조건 5성분 정규화 최소 거리는 OPB 185행 및 기존 10궤도 모두 1e-4 초과(실측값은 로그 참조).
- 카탈로그·OPB rows 파일 SHA-256은 `candidate_list_disjoint.json` 상단에 기록.

## 4. 대칭 아크 축소 메모
- 검증된 m=2 대칭(`Φ_{T/2}(x0)=G x0`, T/2 S-fixed Krawczyk PASS)을 이용한 T/2 단축 적분·G 조립 경로는 이번 배치에서 **미적용**이며, 생산자·독립 검증 모두 전체 주기 체인으로 보수적으로 수행했다. 단축 경로는 다음 단계에서 G를 구간산술로 검증한 뒤에만 도입한다(§`FIXED256_M4_PLAN.md`).

## 5. 파일 안내
- `candidate_list_disjoint.json` — 22개 후보(순위, 지표, f3_raw, 대칭 m=2).
- `m4_batch_input.json` — M4 `sym_arc(T/m)` 배치용 독립 입력(registry + 후보 순서 + 상태).
- `duplicate_zero_assert_log.json` — OPB 185행·기존 10궤도 중복 0건 assert 로그.
- `orbits/<tag>/` — 인증서 `cert_<tag>.json`, `refined.json`, `frame.json`, `plan.json`, `plan_indep.json`, `jet_<tag>.json`, `birkhoff8d_results.json`, `independent1.json`, 로그.
- `FIXED256_M4_PLAN.md` — 256-bit 고정소수점(2^-192, 512-bit 곱, 바깥 반올림) ARM64 커널 설계·단위테스트·속도 기준.
- `ZENODO_v1.6.0_DRAFT.md` — Zenodo v1.6.0 발행 준비 메타데이터 초안(미발행).
- `scripts/` — 후보 선별, 패키지 빌드, 검증 스크립트.
- `SHA256SUMS` — 패키지 파일 체크섬.

## 6. 재현 명령(요약)
```bash
cd three-body-kam/spatial_3d_disjoint_v16
python3 scripts/verify_package.py          # 중복 0건·인증서·해시·독립검증 재검증
sha256sum -c SHA256SUMS
```

한계: 본 패키지는 동료심사 전 초안이며, 22개 후보 중 첫 배치 3개만 인증 완료(나머지 19개는 후보 목록에만 남기고 이번 배치에서 미인증). 수치·시간은 전부 로그·인증서 JSON에서 읽은 실측값이며 추정 계산은 없다.
