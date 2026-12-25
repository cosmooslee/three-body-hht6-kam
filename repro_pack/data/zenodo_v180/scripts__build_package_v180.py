#!/usr/bin/env python3
"""Build README.md, RELEASE_NOTES_v1.8.0.md, ZENODO_v1.8.0_DRAFT.md,
SHA256SUMS.txt and package_manifest.json for spatial_3d_disjoint_v18
(batch 3 of the disjoint unequal-mass spatial Li-Liao orbits, v1.8.0)."""
import hashlib
import json
from pathlib import Path

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v18')
V17 = Path('/workspace/three-body-kam/spatial_3d_disjoint_v17')
CL = json.load(open(ROOT / 'candidate_list_disjoint_v17.json'))
TAGS = json.loads((ROOT / 'certified_tags.json').read_text())['certified_tags']
CAND = {c['tag']: c for c in CL['candidates']}

NOTES = {
    'o4_m15': ('tol=1e-34 계획(3,467스텝). 기본 radius 1e-33·chain_width 1e-27·독립 ① width/eps 1e-27 그대로 PASS '
               '(독립 9,324스텝, K/r 4.45e-6). 파라미터 조정 없음.'),
    'o20_m17': ('tol=1e-34 계획(4,340스텝). 기본 상자 r=1e-33·체인폭 1e-27에서 생산자 4단계 PASS. '
                '독립 ①이 6,020스텝에서 reversor S6(K) 포함 검사 실패 → `resplit_indep.py`(gain>1e30 또는 tail>1e-46 스텝을 '
                'h/2 두 스텝으로 분할, 6,020→6,229스텝) 후 같은 상자·width/eps 1e-27에서 PASS(K/r 3.13e-8, half 1.59e-8).'),
    'o17_m16': ('tol=1e-34 계획(4,424스텝). 기본 상자 r=1e-33·체인폭 1e-27에서 생산자 4단계 PASS. '
                '독립 ①이 6,861스텝에서 Krawczyk 검사 실패(K/r 2.80) → `resplit_indep.py`(gain>1e30 또는 tail>1e-46)로 '
                '6,861→7,090스텝 재계획 후 PASS(K/r 2.71e-6, half 1.04e-4).'),
}

IVW = {t: '1e-27 (기본)' for t in TAGS}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fl(x):
    if isinstance(x, str):
        if '/' in x:
            from fractions import Fraction
            return float(Fraction(x))
        try:
            return float(x)
        except Exception:
            return x
    return x


rows = []
for tag in TAGS:
    d = ROOT / 'orbits' / tag
    c = json.load(open(d / f'cert_{tag}.json'))
    r = json.load(open(d / 'refined.json'))
    s1, s2, s3, s4 = (c['stages'][k] for k in
                      ('1_existence', '2_linear_stability', '3_nonresonance', '4_twist'))
    iv = s1['independent_verifier']
    cd = CAND[tag]
    rows.append(dict(
        tag=tag, name=c['orbit']['name'], m3=c['orbit']['masses'][2], T=r['refined']['T'],
        alpha=s2['alpha'], krein=s2.get('krein_signs'), gap=s3['min_angle_gap_float'],
        gap_mult=s3['min_multiplier_gap_float'], rmin=cd['rmin'], detD=s4['detD'],
        steps=c['cost']['steps'], Kr=s1['krawczyk_ratio_float'],
        halfKr=s1['half_period_FixS_box']['K_ratio_float'],
        radius=s1.get('radius'), cw=s1.get('chain_width'),
        iv_steps=iv['steps'], iv_Kr=iv['K_ratio_float'],
        iv_half=iv.get('half_K_ratio_float'),
        iv_peak=fl(iv.get('peak_deviation')),
        verdict=c['verdict'], stages={k: v['verdict'] for k, v in c['stages'].items()}))

# ---------------- README ----------------
A = []
w = A.append
w('# Spatial (3D) three-body KAM certificates — disjoint unequal-mass Li–Liao orbits, batch 3 (v1.8.0 prep)')
w('')
w('작성: 2026-12-25 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.')
w('')
w('선행 연구 1줄 비교: Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial three-body orbits, and their '
  'continuation to unequal masses*, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — '
  '위 연구는 등질량(185행) 공간 3체 궤도 검증을 다루었고, 본 패키지는 v1.6.0(O₆(1.7)·O₃(1.3)·O₂(0.5))과 '
  'v1.7.0(O₅(1.2)·O₁₃(0.9)·O₂(1.8))에 이어 그 185행·기존 10궤도·v1.6.0 3궤도·v1.7.0 3궤도 어디에도 없는 **비등질량'
  '(m1=m2=1, m3≠1) Li–Liao 공간 3체 궤도**를 자체 4단계 KAM 파이프라인으로 새로 인증하였다(코드·수치 복사 없음).')
w('')
w('## 1. 결과 요약')
w('')
w(f'- 후보 목록: **{CL["n_candidates"]}개** (`candidate_list_disjoint_v17.json`) — v1.6.0의 22후보 중 v1.6.0에서 '
  '인증한 3궤도(O₆(1.7), O₃(1.3), O₂(0.5))를 제외한 19후보다. 이 중 v1.7.0에서 3궤도(O₅(1.2), O₁₃(0.9), O₂(1.8))를 '
  '인증했고, 이번 v1.8.0 배치는 나머지에서 **3궤도를 추가 인증**하였다. 모두 Li & Liao 10,059행 카탈로그의 '
  '선형안정(S) 궤도이며, `OpenPhysics-Bench` 185행(전부 m3=1.0)·기존 인증 10궤도·v1.6.0 3궤도와 **중복 0건**임을 '
  '`assert`로 검증했다(`duplicate_zero_assert_log.json`).')
w(f'- 이번 배치: **{len(rows)}개 궤도 `CERTIFIED`** (4단계 전부 PASS + 독립 ① 235-bit 고정소수점 검증기 PASS). '
  f'19후보 중 누적 6궤도 인증(v1.7.0 3 + v1.8.0 3), 남은 후보 **{CL["n_candidates"] - 6}개**(미인증).')
w('')
w('| 궤도 | 태그 | m3 | T | α (3쌍) | 비공명 갭(각도) | r_min | detD | 단계 수 | K/r (producer) | T/2 K/r | 독립① 단계 | 독립① K/r | 독립① peak |')
w('|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|')
for r in rows:
    alpha = ', '.join(f'{x:.6f}' for x in r['alpha'])
    det = '[' + f"{r['detD'][0]:.6g}, {r['detD'][1]:.6g}" + ']'
    w(f"| **{r['name']}** | `{r['tag']}` | {r['m3']} | {r['T'][:18]} | {alpha} | {r['gap']:.6f} | {r['rmin']:.4f} | "
      f"{det} | {r['steps']} | {r['Kr']:.3e} | {r['halfKr']:.3e} | {r['iv_steps']} | {r['iv_Kr']:.3e} | {r['iv_peak']:.3e} |")
w('')
w('모든 궤도는 T/2에서 SO(3) 환원 8D 차트의 S-fixed Krawczyk 박스가 성립하는 **m=2 대칭**을 가지며, 생산자·독립 검증 모두 '
  '보수적으로 전체 주기 `T`를 검증했다(대칭 아크 T/2 단축 경로는 미적용).')
w('')
w('### 상자 반지름·체인폭 파라미터 (인증서 `radius`/`chain_width` 필드)')
w('')
w('| 태그 | producer radius | producer chain_width | 독립① width/eps | 비고 |')
w('|---|---:|---:|---:|---|')
for r in rows:
    w(f"| `{r['tag']}` | {r['radius']} | {r['cw']} | {IVW.get(r['tag'], '1e-27 (기본)')} | {NOTES.get(r['tag'], '')} |")
w('')
w('- 상자 반지름 `radius`는 Krawczyk 박스 X = z ± r 의 r이며, 체인폭 `chain_width`는 검증된 체인이 제안 경로에서 벗어날 수 있는 상한이다. '
  '세 궤도 모두 기본 파라미터(r=1e-33, chain_width=1e-27)를 그대로 사용하였다. '
  'o20_m17·o17_m16은 독립 ① 검증용 스텝 계획만 `resplit_indep.py`로 세분화(같은 궤도·같은 상자, 스텝 수만 증가)하여 PASS를 확인했다. '
  '수치·코드·연산은 바꾸지 않았다.')
w('')
w('## 2. 중복 0건 증명')
w('- `OpenPhysics-Bench/three-body-stability`의 `liliao_recheck/rows.json` 185행은 전부 Li & Liao 등질량 표(m3=1.0)의 S 행이다.')
w('- v17 후보 19개는 전부 `m3≠1.0`이므로 185행과 질량비부터 배타적이며, 기존 인증 10궤도의 `(idx,m3)` 쌍 및 v1.6.0 3궤도 '
  '(`o6_m17`,`o3_m13`,`o2_m05`)와도 겹치지 않는다. 초기조건 5성분 정규화 최소 거리 실측값은 `duplicate_zero_assert_log.json` 참조 '
  '(OPB 185행·기존 10궤도·v1.6.0 3궤도 모두 `1e-4` 초과 assert).')
w('- 카탈로그·OPB rows 파일 SHA-256은 `candidate_list_disjoint_v17.json` 상단에 기록.')
w('')
w('## 3. 파일 안내')
w('- `candidate_list_disjoint_v17.json` — 19후보(순위·지표·f3_raw·대칭 m=2).')
w('- `duplicate_zero_assert_log.json` — OPB 185행·기존 10궤도·v1.6.0 3궤도 중복 0건 assert 로그.')
w('- `orbits/<tag>/` — 인증서 `cert_<tag>.json`, `refined.json`, `frame.json`, `plan.json`, `plan_indep.json`, '
  '`jet_<tag>.json`, `birkhoff8d_results.json`, `independent1.json`, 단계 로그(`pipeline.log`, `daemon_run.log`).')
w('- `ZENODO_v1.8.0_DRAFT.md` — Zenodo v1.8.0 발행 준비 메타데이터 초안.')
w('- `RELEASE_NOTES_v1.8.0.md` — 릴리스 노트.')
w('- `scripts/` — 후보 목록 빌드, 패키지 빌드, 검증 스크립트.')
w('- `SHA256SUMS.txt` — 패키지 파일 체크섬.')
w('- (참고) `engine/` 등 파이프라인 소스는 워크스페이스에만 두고 **Zenodo 업로드·체크섬 대상에서 제외**한다(핵심 엔진 코드 0줄).')
w('')
w('## 4. 재현 명령(요약)')
w('```bash')
w('cd three-body-kam/spatial_3d_disjoint_v18')
w('python3 scripts/verify_package_v180.py      # 중복 0건·인증서·해시·독립검증 재검증')
w('sha256sum -c SHA256SUMS.txt')
w('```')
w('')
w(f'한계: 본 패키지는 동료심사 전 초안이며, 19후보 중 6개(v1.7.0 3 + v1.8.0 3)만 인증 완료(나머지 '
  f'{CL["n_candidates"] - 6}개는 후보 목록에만 남김). 수치는 전부 인증서 JSON·로그에서 읽은 실측값이다.')
(ROOT / 'README.md').write_text('\n'.join(A) + '\n', encoding='utf-8')

# ---------------- Zenodo draft ----------------
B = []
z = B.append
z('# Zenodo v1.8.0 발행 준비 메타데이터 초안')
z('')
z('- Title: Spatial three-body KAM certificates for disjoint unequal-mass Li–Liao orbits, batch 3 (v1.8.0)')
z('- Author: Lee, Dongkeun (CosmoSpace Inc., Busan)')
z('- Version: v1.8.0-2026-12-25')
z('- License: CC-BY-4.0')
z('- Related identifiers: v1.7.0 10.5281/zenodo.25618481 (직전 버전, 2026-12-25 발행); v1.4.0 10.5281/zenodo.25409785 (References)')
z('- 선행 연구 비교(1줄): Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability '
  '— 등질량 185행 검증; 본 자료는 비등질량(m3≠1) Li–Liao 신규 궤도에 대한 자체 clean-room 4단계 KAM 인증 및 독립 235-bit 검증.')
z('')
z('## Description')
z('')
names = ', '.join(f"{r['name']} (m3={r['m3']})" for r in rows)
z(f'We certify existence, linear stability, non-resonance and third-order Birkhoff twist for {len(rows)} additional spatial (3D) '
  f'equal-two-mass (m1=m2=1, m3!=1) periodic orbits of the three-body problem from the Li & Liao 10,059-row catalogue: {names}. '
  'All are disjoint from the 185 equal-mass rows rechecked in arXiv:2612.37210v1, from our previously certified 10 unequal-mass '
  'spatial orbits, and from the three v1.6.0 orbits (O_6(1.7), O_3(1.3), O_2(0.5)) and three v1.7.0 orbits (O_5(1.2), O_13(0.9), '
  'O_2(1.8)). Each certificate has four PASS stages and an independent 235-bit fixed-point stage-1 verification. '
  'The package lists the 19-orbit disjoint candidate list (13 not yet certified after v1.7.0+v1.8.0) with a zero-overlap assert log.')
z('')
z('## Files')
z('- `candidate_list_disjoint_v17.json`, `duplicate_zero_assert_log.json`')
for r in rows:
    z(f"- `orbits/{r['tag']}/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs")
z('- `README.md`, `RELEASE_NOTES_v1.8.0.md`, `SHA256SUMS.txt`, `verification_log.json`')
z('')
z('## Citation prior work')
z('Chen, Y., Chen, Y., Liang, K., Yuille, A. (2026). Linear and KAM stability of spatial three-body orbits, and their continuation '
  'to unequal masses. arXiv:2612.37210v1; OpenPhysics-Bench/three-body-stability dataset.')
(ROOT / 'ZENODO_v1.8.0_DRAFT.md').write_text('\n'.join(B) + '\n', encoding='utf-8')

# ---------------- Release notes ----------------
C = []
C.append('# Release Notes v1.8.0 (2026-12-25, prep)')
C.append('')
C.append('- Batch 3 of disjoint unequal-mass spatial (3D) Li–Liao orbits: 3 additional certified orbits (6 of 19 certified cumulatively, 13 pending).')
for r in rows:
    C.append(f"- CERTIFIED {r['name']} (`{r['tag']}`): m3={r['m3']}, T={r['T'][:18]}, α={[round(x, 6) for x in r['alpha']]}, "
             f"gap_angle={r['gap']:.6f}, detD={r['detD']}, steps={r['steps']}, 4 stages PASS (K/r {r['Kr']:.3e}, T/2 {r['halfKr']:.3e}), "
             f"radius={r['radius']} chain_width={r['cw']}, independent ① PASS ({r['iv_steps']} steps, K/r {r['iv_Kr']:.3e}).")
C.append('- Parameter notes: all three use the default box radius 1e-33 / chain width 1e-27 / independent width=eps 1e-27. '
         'o20_m17 and o17_m16 independent stage-1 plans were resplit with resplit_indep.py (6,020→6,229 and 6,861→7,090 steps) '
         'before the independent PASS; o4_m15 passed with no retuning.')
C.append('- Compared with arXiv:2612.37210v1 (Chen et al., Dec 2026): equal-mass 185-row recheck vs unequal-mass disjoint batch 3; '
         'clean-room CosmoSpace pipeline.')
(ROOT / 'RELEASE_NOTES_v1.8.0.md').write_text('\n'.join(C) + '\n', encoding='utf-8')

# ---------------- SHA256SUMS.txt + manifest ----------------
files = []
for p in sorted(ROOT.iterdir()):
    if p.is_file() and p.name not in ('SHA256SUMS.txt', 'SHA256SUMS', 'package_manifest.json'):
        files.append(p)
for sub in ('orbits', 'scripts'):
    for p in sorted((ROOT / sub).rglob('*')):
        if p.is_file() and '__pycache__' not in str(p):
            files.append(p)
lines = []
for p in files:
    rel = p.relative_to(ROOT).as_posix()
    lines.append(f'{sha(p)}  ./{rel}')
(ROOT / 'SHA256SUMS.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
manifest = dict(created='2026-12-25', package='spatial_3d_disjoint_v18', status='v1.8.0 prep (not published)',
                n_candidates=CL['n_candidates'], n_certified=len(TAGS), certified_tags=TAGS,
                sha256sums_sha256=sha(ROOT / 'SHA256SUMS.txt'), files=len(files))
(ROOT / 'package_manifest.json').write_text(json.dumps(manifest, indent=1, ensure_ascii=False))
print('wrote README, ZENODO draft, release notes, SHA256SUMS.txt, manifest; files=', len(files))
