# Spatial (3D) three-body KAM certificates — disjoint unequal-mass Li–Liao orbits, batch 3 (v1.8.0 prep)

작성: 2026-12-25 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.

선행 연구 1줄 비교: Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses*, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 위 연구는 등질량(185행) 공간 3체 궤도 검증을 다루었고, 본 패키지는 v1.6.0(O₆(1.7)·O₃(1.3)·O₂(0.5))과 v1.7.0(O₅(1.2)·O₁₃(0.9)·O₂(1.8))에 이어 그 185행·기존 10궤도·v1.6.0 3궤도·v1.7.0 3궤도 어디에도 없는 **비등질량(m1=m2=1, m3≠1) Li–Liao 공간 3체 궤도**를 자체 4단계 KAM 파이프라인으로 새로 인증하였다(코드·수치 복사 없음).

## 1. 결과 요약

- 후보 목록: **19개** (`candidate_list_disjoint_v17.json`) — v1.6.0의 22후보 중 v1.6.0에서 인증한 3궤도(O₆(1.7), O₃(1.3), O₂(0.5))를 제외한 19후보다. 이 중 v1.7.0에서 3궤도(O₅(1.2), O₁₃(0.9), O₂(1.8))를 인증했고, 이번 v1.8.0 배치는 나머지에서 **3궤도를 추가 인증**하였다. 모두 Li & Liao 10,059행 카탈로그의 선형안정(S) 궤도이며, `OpenPhysics-Bench` 185행(전부 m3=1.0)·기존 인증 10궤도·v1.6.0 3궤도와 **중복 0건**임을 `assert`로 검증했다(`duplicate_zero_assert_log.json`).
- 이번 배치: **3개 궤도 `CERTIFIED`** (4단계 전부 PASS + 독립 ① 235-bit 고정소수점 검증기 PASS). 19후보 중 누적 6궤도 인증(v1.7.0 3 + v1.8.0 3), 남은 후보 **13개**(미인증).

| 궤도 | 태그 | m3 | T | α (3쌍) | 비공명 갭(각도) | r_min | detD | 단계 수 | K/r (producer) | T/2 K/r | 독립① 단계 | 독립① K/r | 독립① peak |
|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| **O_4(1.5)** | `o4_m15` | 1.5 | 18.396708305618302 | 0.465992, 0.177273, 0.025718 | 0.002189 | 0.0389 | [-56.6701, -19.0329] | 3467 | 4.186e-05 | 1.531e-05 | 9324 | 1.418e-05 | 2.955e-28 |
| **O_20(1.7)** | `o20_m17` | 1.7 | 29.027743841316564 | 0.428872, 0.249562, 0.129694 | 0.001751 | 0.1025 | [-288.976, -288.957] | 4340 | 3.036e-05 | 1.632e-05 | 6229 | 3.134e-08 | 4.877e-29 |
| **O_17(1.6)** | `o17_m16` | 1.6 | 28.104638296412710 | 0.478431, 0.089614, 0.003778 | 0.003778 | 0.0817 | [-129.137, -129.105] | 4424 | 3.749e-03 | 2.043e-03 | 7090 | 2.711e-06 | 8.180e-29 |

모든 궤도는 T/2에서 SO(3) 환원 8D 차트의 S-fixed Krawczyk 박스가 성립하는 **m=2 대칭**을 가지며, 생산자·독립 검증 모두 보수적으로 전체 주기 `T`를 검증했다(대칭 아크 T/2 단축 경로는 미적용).

### 상자 반지름·체인폭 파라미터 (인증서 `radius`/`chain_width` 필드)

| 태그 | producer radius | producer chain_width | 독립① width/eps | 비고 |
|---|---:|---:|---:|---|
| `o4_m15` | 1e-33 | 1e-27 | 1e-27 (기본) | tol=1e-34 계획(3,467스텝). 기본 radius 1e-33·chain_width 1e-27·독립 ① width/eps 1e-27 그대로 PASS (독립 9,324스텝, K/r 4.45e-6). 파라미터 조정 없음. |
| `o20_m17` | 1e-33 | 1e-27 | 1e-27 (기본) | tol=1e-34 계획(4,340스텝). 기본 상자 r=1e-33·체인폭 1e-27에서 생산자 4단계 PASS. 독립 ①이 6,020스텝에서 reversor S6(K) 포함 검사 실패 → `resplit_indep.py`(gain>1e30 또는 tail>1e-46 스텝을 h/2 두 스텝으로 분할, 6,020→6,229스텝) 후 같은 상자·width/eps 1e-27에서 PASS(K/r 3.13e-8, half 1.59e-8). |
| `o17_m16` | 1e-33 | 1e-27 | 1e-27 (기본) | tol=1e-34 계획(4,424스텝). 기본 상자 r=1e-33·체인폭 1e-27에서 생산자 4단계 PASS. 독립 ①이 6,861스텝에서 Krawczyk 검사 실패(K/r 2.80) → `resplit_indep.py`(gain>1e30 또는 tail>1e-46)로 6,861→7,090스텝 재계획 후 PASS(K/r 2.71e-6, half 1.04e-4). |

- 상자 반지름 `radius`는 Krawczyk 박스 X = z ± r 의 r이며, 체인폭 `chain_width`는 검증된 체인이 제안 경로에서 벗어날 수 있는 상한이다. 세 궤도 모두 기본 파라미터(r=1e-33, chain_width=1e-27)를 그대로 사용하였다. o20_m17·o17_m16은 독립 ① 검증용 스텝 계획만 `resplit_indep.py`로 세분화(같은 궤도·같은 상자, 스텝 수만 증가)하여 PASS를 확인했다. 수치·코드·연산은 바꾸지 않았다.

## 2. 중복 0건 증명
- `OpenPhysics-Bench/three-body-stability`의 `liliao_recheck/rows.json` 185행은 전부 Li & Liao 등질량 표(m3=1.0)의 S 행이다.
- v17 후보 19개는 전부 `m3≠1.0`이므로 185행과 질량비부터 배타적이며, 기존 인증 10궤도의 `(idx,m3)` 쌍 및 v1.6.0 3궤도 (`o6_m17`,`o3_m13`,`o2_m05`)와도 겹치지 않는다. 초기조건 5성분 정규화 최소 거리 실측값은 `duplicate_zero_assert_log.json` 참조 (OPB 185행·기존 10궤도·v1.6.0 3궤도 모두 `1e-4` 초과 assert).
- 카탈로그·OPB rows 파일 SHA-256은 `candidate_list_disjoint_v17.json` 상단에 기록.

## 3. 파일 안내
- `candidate_list_disjoint_v17.json` — 19후보(순위·지표·f3_raw·대칭 m=2).
- `duplicate_zero_assert_log.json` — OPB 185행·기존 10궤도·v1.6.0 3궤도 중복 0건 assert 로그.
- `orbits/<tag>/` — 인증서 `cert_<tag>.json`, `refined.json`, `frame.json`, `plan.json`, `plan_indep.json`, `jet_<tag>.json`, `birkhoff8d_results.json`, `independent1.json`, 단계 로그(`pipeline.log`, `daemon_run.log`).
- `ZENODO_v1.8.0_DRAFT.md` — Zenodo v1.8.0 발행 준비 메타데이터 초안.
- `RELEASE_NOTES_v1.8.0.md` — 릴리스 노트.
- `scripts/` — 후보 목록 빌드, 패키지 빌드, 검증 스크립트.
- `SHA256SUMS.txt` — 패키지 파일 체크섬.
- (참고) `engine/` 등 파이프라인 소스는 워크스페이스에만 두고 **Zenodo 업로드·체크섬 대상에서 제외**한다(핵심 엔진 코드 0줄).

## 4. 재현 명령(요약)
```bash
cd three-body-kam/spatial_3d_disjoint_v18
python3 scripts/verify_package_v180.py      # 중복 0건·인증서·해시·독립검증 재검증
sha256sum -c SHA256SUMS.txt
```

한계: 본 패키지는 동료심사 전 초안이며, 19후보 중 6개(v1.7.0 3 + v1.8.0 3)만 인증 완료(나머지 13개는 후보 목록에만 남김). 수치는 전부 인증서 JSON·로그에서 읽은 실측값이다.
