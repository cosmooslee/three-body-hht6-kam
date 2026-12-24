import json, hashlib, os, sys
from pathlib import Path
from fractions import Fraction

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v16')
CL = json.load(open(ROOT/'candidate_list_disjoint.json'))
CERT_TAGS = ['o6_m17', 'o3_m13', 'o2_m05']
TIMINGS = {
  'o6_m17': dict(host='Mac mini M4 (arm64, nice -n 10, 3 workers)', engine_build_s=1081.2, engine_workers=3,
                 plan_s=89.2+251.3+154.6, refine_s=165.0, indep_steps=1503, indep_s=646.0,
                 symmetry_m=2, arc_used=False),
  'o3_m13': dict(host='local x86_64 VM (nice -n 10, 2 workers)', engine_build_s=1896.9, engine_workers=2,
                 plan_s=920.0, refine_s=497.0, indep_steps=2772, indep_s=2439.9,
                 symmetry_m=2, arc_used=False),
  'o2_m05': dict(host='local x86_64 VM (nice -n 10, 2 workers)', engine_build_s=1646.7, engine_workers=2,
                 plan_s=1110.0, refine_s=291.0, indep_steps=2036, indep_s=1776.1,
                 symmetry_m=2, arc_used=False),
}

def fl(x):
    if isinstance(x, str) and '/' in x:
        return float(Fraction(x))
    return float(x)

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

rows=[]
for tag in CERT_TAGS:
    d=ROOT/'orbits'/tag
    c=json.load(open(d/f'cert_{tag}.json'))
    r=json.load(open(d/'refined.json'))
    s1=c['stages']['1_existence']; s2=c['stages']['2_linear_stability']; s3=c['stages']['3_nonresonance']; s4=c['stages']['4_twist']
    iv=s1.get('independent_verifier',{})
    T=r['refined']['T']
    al=s2['alpha']
    rows.append(dict(tag=tag, name=c['orbit']['name'], masses=c['orbit']['masses'], T=T,
        alpha=al, krein=s2['krein_signs'], gap_ang=s3['min_angle_gap_float'], gap_mult=s3['min_multiplier_gap_float'],
        rmin=next(x['rmin'] for x in CL['candidates'] if x['tag']==tag),
        cmin=next(x['cmin'] for x in CL['candidates'] if x['tag']==tag),
        detD=s4['detD'], detD_width=s4['detD_width'], steps=c['cost']['steps'],
        Kr=s1['krawczyk_ratio_float'], halfKr=s1['half_period_FixS_box']['K_ratio_float'],
        crossings=s1['crossings'], verdict=c['verdict'],
        iv_verdict=iv.get('verdict'), iv_steps=iv.get('steps'), iv_Kr=iv.get('K_ratio_float'),
        iv_halfKr=iv.get('half_K_ratio_float'), iv_peak=iv.get('peak_deviation'),
        iv_peak_float=fl(iv['peak_deviation']) if iv.get('peak_deviation') is not None else None,
        timing=TIMINGS[tag]))

# README
lines=[]
A=lines.append
A('# Spatial (3D) three-body KAM certificates — disjoint new Li–Liao orbits (v1.6.0 prep)')
A('')
A('작성: 2026-12-25 (KST) · CosmoSpace 독점 IP — 전 코드 clean-room 자체 구현.')
A('')
A('선행 연구 1줄 비교: Chen, Chen, Liang, Yuille, *Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses*, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 위 연구는 등질량(185행) 공간 3체 궤도 검증·대칭 아크 축소를 다루었고, 본 패키지는 그 185행과 기존 10궤도에 없는 **비등질량(m1=m2=1, m3≠1) Li–Liao 공간 3체 궤도**를 자체 4단계 KAM 파이프라인으로 새로 인증하였다(코드·수치 복사 없음).')
A('')
A('## 1. 결과 요약')
A('')
A(f'- 후보 목록: **{CL["n_candidates"]}개** (`candidate_list_disjoint.json`) — 모두 Li & Liao 10,059행 카탈로그의 선형안정(S) 궤도 중, `OpenPhysics-Bench` 185행(전부 m3=1.0)과 기존 인증 10궤도에 **중복 0건**임을 `assert`로 검증(`duplicate_zero_assert_log.json`).')
A('- 이번 첫 통과 배치: **3개 궤도 `CERTIFIED`** (4단계 전부 PASS + 독립 ① 235-bit 고정소수점 검증기 PASS).')
A('')
A('| 궤도 | 태그 | m3 | T | α (3쌍) | 비공명 갭(각도) | r_min | detD | 단계 수 | K/r (producer) | 독립① 단계 | 독립① K/r | 독립① peak |')
A('|---|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|')
for r in rows:
    alpha=', '.join(f'{x:.6f}' for x in r['alpha'])
    det='['+f"{r['detD'][0]:.6g}, {r['detD'][1]:.6g}"+']'
    peak=f"{r['iv_peak_float']:.3e}" if r['iv_peak_float'] is not None else '—'
    A(f"| **{r['name']}** | `{r['tag']}` | {r['masses'][2]} | {r['T'][:18]} | {alpha} | {r['gap_ang']:.6f} | {r['rmin']:.4f} | {det} | {r['steps']} | {r['Kr']:.3e} | {r['iv_steps']} | {r['iv_Kr']:.3e} | {peak} |")
A('')
A('모든 궤도는 T/2에서 SO(3) 환원 8D 차트의 S-fixed Krawczyk 박스가 성립하는 **m=2 대칭**을 가지며, 이번 배치의 생산자 체인은 보수적으로 전체 주기 `T`를 검증했다(대칭 G 자체는 T/2 Krawczyk으로 엄밀 검증; 축소 T/2 적분 경로는 2단계 과제, 아래 §4).')
A('')
A('## 2. 궤도별 실측 시간 및 단축 배수')
A('')
A('| 궤도 | 엔진 캐시 빌드 | 워커 | 실효 s/step | plan 단계 | refine | 독립① 캐시 | 독립① s/step | 대칭 m | 단축 경로 |')
A('|---|---:|---:|---:|---:|---:|---:|---:|---:|---|')
for r in rows:
    t=r['timing']; eff=t['engine_build_s']/r['steps']; ind=t['indep_s']; isr=f"{ind:.0f}s" if ind else '—'; ispe=f"{ind/r['iv_steps']:.2f}" if ind else '—'
    A(f"| {r['name']} | {t['engine_build_s']:.1f}s ({t['host']}) | {t['engine_workers']} | {eff:.2f} | {t['plan_s']:.0f}s | {t['refine_s']:.0f}s | {isr} | {ispe} | {t['symmetry_m']} | {'예' if t['arc_used'] else '미적용(전체 주기 폴백)'} |")
A('')
A('- `o6_m17`: 초기조건 정제(|F| 5.4e-78) M4, C 엔진 캐시 1,268스텝(3워커, 1,081.2s), 검증 K/r 3.67e-6, T/2 K/r 4.73e-7, 독립① 1,503스텝 K/r 3.40e-9 peak 3.34e-26.')
A('- `o3_m13`: 초기조건 정제(|F| 1.05e-77) 로컬, C 엔진 캐시 1,231스텝(2워커, 1,896.9s), 검증 K/r 1.63e-4, T/2 K/r 7.69e-5, 독립① 2,772스텝 K/r 9.56e-7 peak 2.59e-25.')
A('- `o2_m05`: 초기조건 정제(|F| 6.35e-77) 로컬, tol=1e-34 재플랜 744스텝(2워커, 1,646.7s), 검증 K/r 4.19e-8, T/2 K/r 1.76e-9, 독립① 2,036스텝 K/r 4.31e-11 peak 5.44e-25.')
A('')
A('## 3. 중복 0건 증명')
A('- `OpenPhysics-Bench/three-body-stability`의 `liliao_recheck/rows.json` 185행은 전부 Li & Liao 등질량 표(m3=1.0, 1,504행)의 S 행이다(코드 매핑·assert: `duplicate_zero_assert_log.json`).')
A('- 선별 후보 22개는 전부 `m3≠1.0`이므로 185행과 질량비부터 배타적이며, 기존 인증 10궤도의 `(idx,m3)` 쌍과도 겹치지 않는다. 초기조건 5성분 정규화 최소 거리는 OPB 185행 및 기존 10궤도 모두 1e-4 초과(실측값은 로그 참조).')
A('- 카탈로그·OPB rows 파일 SHA-256은 `candidate_list_disjoint.json` 상단에 기록.')
A('')
A('## 4. 대칭 아크 축소 메모')
A('- 검증된 m=2 대칭(`Φ_{T/2}(x0)=G x0`, T/2 S-fixed Krawczyk PASS)을 이용한 T/2 단축 적분·G 조립 경로는 이번 배치에서 **미적용**이며, 생산자·독립 검증 모두 전체 주기 체인으로 보수적으로 수행했다. 단축 경로는 다음 단계에서 G를 구간산술로 검증한 뒤에만 도입한다(§`FIXED256_M4_PLAN.md`).')
A('')
A('## 5. 파일 안내')
A('- `candidate_list_disjoint.json` — 22개 후보(순위, 지표, f3_raw, 대칭 m=2).')
A('- `m4_batch_input.json` — M4 `sym_arc(T/m)` 배치용 독립 입력(registry + 후보 순서 + 상태).')
A('- `duplicate_zero_assert_log.json` — OPB 185행·기존 10궤도 중복 0건 assert 로그.')
A('- `orbits/<tag>/` — 인증서 `cert_<tag>.json`, `refined.json`, `frame.json`, `plan.json`, `plan_indep.json`, `jet_<tag>.json`, `birkhoff8d_results.json`, `independent1.json`, 로그.')
A('- `FIXED256_M4_PLAN.md` — 256-bit 고정소수점(2^-192, 512-bit 곱, 바깥 반올림) ARM64 커널 설계·단위테스트·속도 기준.')
A('- `ZENODO_v1.6.0_DRAFT.md` — Zenodo v1.6.0 발행 준비 메타데이터 초안(미발행).')
A('- `scripts/` — 후보 선별, 패키지 빌드, 검증 스크립트.')
A('- `SHA256SUMS` — 패키지 파일 체크섬.')
A('')
A('## 6. 재현 명령(요약)')
A('```bash')
A('cd three-body-kam/spatial_3d_disjoint_v16')
A('python3 scripts/verify_package.py          # 중복 0건·인증서·해시·독립검증 재검증')
A('sha256sum -c SHA256SUMS')
A('```')
A('')
A('한계: 본 패키지는 동료심사 전 초안이며, 22개 후보 중 첫 배치 3개만 인증 완료(나머지 19개는 후보 목록에만 남기고 이번 배치에서 미인증). 수치·시간은 전부 로그·인증서 JSON에서 읽은 실측값이며 추정 계산은 없다.')
(ROOT/'README.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')

# Zenodo draft
z=[]
B=z.append
B('# Zenodo v1.6.0 발행 준비 메타데이터 초안 (미발행)')
B('')
B('- Title: Spatial three-body KAM certificates for disjoint unequal-mass Li–Liao orbits (v1.6.0)')
B('- Author: Lee, Dongkeun (CosmoSpace Inc., Busan)')
B('- Version: v1.6.0-2026-12-25')
B('- License: CC-BY-4.0')
B('- Related identifiers: v1.4.0 10.5281/zenodo.25409785; v1.5.0 prep DOI 10.5281/zenodo.25593997 (본 v1.6.0은 아직 Publish 안 함).')
B('- 선행 연구 비교(1줄): Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 등질량 185행 검증; 본 자료는 비등질량(m3≠1) Li–Liao 신규 궤도 3개에 대한 자체 clean-room 4단계 KAM 인증 및 독립 235-bit 검증.')
B('')
B('## Description')
B('')
B('We certify existence, linear stability, non-resonance and third-order Birkhoff twist for three additional spatial (3D) equal-two-mass (m1=m2=1, m3≠1) periodic orbits of the three-body problem from the Li & Liao 10,059-row catalogue: O_6(1.7), O_3(1.3) and O_2(0.5). All three are disjoint from the 185 equal-mass rows rechecked in arXiv:2612.37210v1 and from our previously certified 10 unequal-mass spatial orbits. Each certificate has four PASS stages and an independent 235-bit fixed-point stage-1 verification.')
B('')
B('## Files')
B('- `candidate_list_disjoint.json`, `duplicate_zero_assert_log.json`')
B('- `orbits/o6_m17/`, `orbits/o3_m13/`, `orbits/o2_m05/` — certificates, plans, frames, refined starts, jets, independent verification and logs')
B('- `FIXED256_M4_PLAN.md`, `README.md`, `SHA256SUMS`')
B('')
B('## Citation prior work')
B('Chen, Y., Chen, Y., Liang, K., Yuille, A. (2026). Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses. arXiv:2612.37210v1; OpenPhysics-Bench/three-body-stability dataset.')
(ROOT/'ZENODO_v1.6.0_DRAFT.md').write_text('\n'.join(z)+'\n', encoding='utf-8')

# Release notes
rn=[]
C=rn.append
C('# Release Notes v1.6.0 (2026-12-25, prep)')
C('')
C('- Spatial 3D 3-body disjoint Li–Liao orbits: 22 candidate list, 0 overlap with OPB 185 rows + existing 10 orbits (assert log).')
for r in rows:
    C(f"- CERTIFIED {r['name']} (`{r['tag']}`): m3={r['masses'][2]}, T={r['T'][:18]}, α={[round(x,6) for x in r['alpha']]}, gap_angle={r['gap_ang']:.6f}, detD={r['detD']}, stages 4/4 PASS, independent ① PASS ({r['iv_steps']} steps, K/r {r['iv_Kr']:.3e}).")
C('- Compared with arXiv:2612.37210v1 (Chen et al., Dec 2026): equal-mass 185-row recheck vs this unequal-mass disjoint batch; clean-room CosmoSpace pipeline.')
C('- FIXED256_M4_PLAN.md added (256-bit fixed point, 2^-192 scale, 512-bit exact multiply, outward rounding, tests, speed criteria).')
(ROOT/'RELEASE_NOTES_v1.6.0.md').write_text('\n'.join(rn)+'\n', encoding='utf-8')
print('wrote README, ZENODO draft, release notes')
