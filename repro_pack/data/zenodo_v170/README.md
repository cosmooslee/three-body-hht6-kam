# Spatial (3D) three-body KAM certificates — disjoint unequal-mass Li–Liao orbits, batch 2 (v1.7.0 prep)

작성: 2026-12-25 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.

선행 연구 1줄 비교: Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses*, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 위 연구는 등질량(185행) 공간 3체 궤도 검증을 다루었고, 본 패키지는 v1.6.0(O₆(1.7)·O₃(1.3)·O₂(0.5))에 이어 그 185행·기존 10궤도·v1.6.0 3궤도 어디에도 없는 **비등질량(m1=m2=1, m3≠1) Li–Liao 공간 3체 궤도**를 자체 4단계 KAM 파이프라인으로 새로 인증하였다(코드·수치 복사 없음).

## 1. 결과 요약

- 후보 목록: **19개** (`candidate_list_disjoint_v17.json`) — v1.6.0의 22후보 중 v1.6.0에서 인증한 3궤도(O₆(1.7), O₃(1.3), O₂(0.5))를 제외한 나머지 19후보다. 모두 Li & Liao 10,059행 카탈로그의 선형안정(S) 궤도이며, `OpenPhysics-Bench` 185행(전부 m3=1.0)·기존 인증 10궤도·v1.6.0 3궤도와 **중복 0건**임을 `assert`로 검증했다(`duplicate_zero_assert_log.json`).
- 이번 배치: **3개 궤도 `CERTIFIED`** (4단계 전부 PASS + 독립 ① 235-bit 고정소수점 검증기 PASS). 남은 후보 **16개**(미인증).

| 궤도 | 태그 | m3 | T | α (3쌍) | 비공명 갭(각도) | r_min | detD | 단계 수 | K/r (producer) | T/2 K/r | 독립① 단계 | 독립① K/r | 독립① peak |
|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| **O_5(1.2)** | `o5_m12` | 1.2 | 7.8921528301593990 | 0.061716, 0.011964, 0.010102 | 0.001861 | 0.0510 | [-70.7315, -70.6718] | 1376 | 1.266e-05 | 9.879e-06 | 3096 | 1.108e-03 | 5.762e-28 |
| **O_13(0.9)** | `o13_m09` | 0.9 | 19.003137044645934 | 0.422207, 0.160343, 0.105474 | 0.003953 | 0.1223 | [-514.492, -506.872] | 2593 | 2.595e-07 | 1.718e-07 | 3007 | 1.326e-03 | 1.593e-22 |
| **O_2(1.8)** | `o2_m18` | 1.8 | 10.370443512281786 | 0.487752, 0.078353, 0.012824 | 0.001153 | 0.0305 | [-55.4738, -49.029] | 2134 | 4.869e-06 | 2.777e-07 | 6809 | 3.504e-08 | 3.379e-28 |

모든 궤도는 T/2에서 SO(3) 환원 8D 차트의 S-fixed Krawczyk 박스가 성립하는 **m=2 대칭**을 가지며, 생산자·독립 검증 모두 보수적으로 전체 주기 `T`를 검증했다(대칭 아크 T/2 단축 경로는 미적용).

### 상자 반지름·체인폭 파라미터 (인증서 `radius`/`chain_width` 필드)

| 태그 | producer radius | producer chain_width | 독립① width/eps | 비고 |
|---|---:|---:|---:|---|
| `o5_m12` | 1e-32 | 1e-27 | 1e-27 (기본) | 밀집 근접조우 때문에 tol=1e-34로 재계획(1,376스텝). 기본 상자 r=1e-33에서는 독립 ① 검증기의 S6(K) 포함 검사가 실패해(phi 비 8.84) 생산자·독립 모두 r=1e-32로 재검증했다(체인폭 1e-27 유지). |
| `o13_m09` | 1e-26 | 1e-21 | 3e-22 | tol=1e-30 계획(2,593스텝). 이 궤도는 기본 r=1e-33·체인폭 1e-27에서 K/r 2.60>1·S6(K) 실패 — r=1e-26·chain_width 1e-21로 재검증, 독립 ①은 width/eps=3e-22로 통과(K/r 0.00133). |
| `o2_m18` | 1e-33 | 1e-27 | 1e-27 (기본) | 밀집 근접조우 때문에 tol=1e-34로 계획(2,134스텝). 기본 상자 r=1e-33·체인폭 1e-27·독립 ① 기본 width/eps(1e-27)에서 그대로 PASS(K/r 4.87e-6, 독립 6,809스텝 K/r 3.50e-8). |

- 상자 반지름 `radius`는 Krawczyk 박스 X = z ± r 의 r이며, 체인폭 `chain_width`는 검증된 체인이 제안 경로에서 벗어날 수 있는 상한이다. 값은 검증기가 CLI 인자로 받는 자유 파라미터이고, 각 궤도는 기본값(r=1e-33)에서 Krawczyk/S6(K) 포함 검사가 성립하도록 조정한 뒤 생산자(Arb 200-bit)와 독립 ①(235-bit 고정소수점) **둘 다 같은 상자에서** PASS를 확인했다. 수치·코드·연산은 바꾸지 않았다.

## 2. 중복 0건 증명
- `OpenPhysics-Bench/three-body-stability`의 `liliao_recheck/rows.json` 185행은 전부 Li & Liao 등질량 표(m3=1.0)의 S 행이다.
- v17 후보 19개는 전부 `m3≠1.0`이므로 185행과 질량비부터 배타적이며, 기존 인증 10궤도의 `(idx,m3)` 쌍 및 v1.6.0 3궤도 (`o6_m17`,`o3_m13`,`o2_m05`)와도 겹치지 않는다. 초기조건 5성분 정규화 최소 거리 실측값은 `duplicate_zero_assert_log.json` 참조 (OPB 185행·기존 10궤도·v1.6.0 3궤도 모두 `1e-4` 초과 assert).
- 카탈로그·OPB rows 파일 SHA-256은 `candidate_list_disjoint_v17.json` 상단에 기록.

## 3. 파일 안내
- `candidate_list_disjoint_v17.json` — 남은 19후보(순위·지표·f3_raw·대칭 m=2).
- `duplicate_zero_assert_log.json` — OPB 185행·기존 10궤도·v1.6.0 3궤도 중복 0건 assert 로그.
- `orbits/<tag>/` — 인증서 `cert_<tag>.json`, `refined.json`, `frame.json`, `plan.json`, `plan_indep.json`, `jet_<tag>.json`, `birkhoff8d_results.json`, `independent1.json`, 각 단계 로그.
- `ZENODO_v1.7.0_DRAFT.md` — Zenodo v1.7.0 발행 준비 메타데이터 초안.
- `RELEASE_NOTES_v1.7.0.md` — 릴리스 노트.
- `scripts/` — 후보 목록 빌드, 패키지 빌드, 검증 스크립트.
- `SHA256SUMS.txt` — 패키지 파일 체크섬.
- (참고) `engine/` — 자체 파이프라인 소스 사본은 워크스페이스에만 두고 **Zenodo 업로드·체크섬 대상에서 제외**한다(핵심 엔진 코드 0줄).

## 4. 재현 명령(요약)
```bash
cd three-body-kam/spatial_3d_disjoint_v17
python3 scripts/verify_package.py      # 중복 0건·인증서·해시·독립검증 재검증
sha256sum -c SHA256SUMS.txt
```

한계: 본 패키지는 동료심사 전 초안이며, 19후보 중 3개만 인증 완료(나머지 16개는 후보 목록에만 남김). 수치는 전부 인증서 JSON·로그에서 읽은 실측값이다.
