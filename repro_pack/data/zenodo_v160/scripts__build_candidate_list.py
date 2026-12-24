import os, sys, json, re, hashlib, math
from pathlib import Path

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v16')
CAT = Path('/workspace/three-body-kam/expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt')
ENG = Path('/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine')
OPB = Path('/workspace/downloads/opb_compare/opb_rows.json')
CERT = Path('/workspace/three-body-kam/paper3_3d_unequal/data/summary_orbits.json')

def parse_catalogue():
    rows=[]
    for line in CAT.read_text().splitlines():
        m=re.match(r'\s*O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])\s*$', line)
        if m:
            rows.append(dict(idx=int(m.group(1)), m3=float(m.group(2)), m3_str=m.group(2),
                             z0=float(m.group(3)), vx=float(m.group(4)), vy=float(m.group(5)),
                             vz=float(m.group(6)), T=float(m.group(7)), S=m.group(8),
                             printed=[m.group(3),m.group(4),m.group(5),m.group(6),m.group(7)]))
    return rows

cat = parse_catalogue()
assert len(cat)==10059
by_key = {(r['idx'], round(r['m3'],1)): r for r in cat}
eq_rows = [r for r in cat if r['m3']==1.0]
eq_rows.sort(key=lambda r: r['idx'])
assert len(eq_rows)==1504
opb = json.load(open(OPB))['rows']
assert len(opb)==185
opb_ids = [r['row'] for r in opb]
assert len(set(opb_ids))==185
opb_orbits = []
for r in opb:
    row = r['row']; assert 1 <= row <= len(eq_rows)
    c = eq_rows[row-1]; assert c['S']=='S'
    opb_orbits.append(dict(row=row, verdict=r['verdict'], idx=c['idx'], m3=c['m3'], z0=c['z0'], vx=c['vx'], vy=c['vy'], vz=c['vz'], T=c['T']))
cert = json.load(open(CERT))
cidx = {(o['idx'], round(o['m3'],1)): o for o in cert}
assert len(cidx)==10

res=[]
cand15=json.load(open(ENG/'candidates.json'))
s15map={(d['idx'],d['m3']): d for d in json.load(open(ENG/'screen15.json'))}
for c in cand15:
    key=(c['idx'], round(c['m3'],1)); d=s15map.get(key,{})
    if not d.get('elliptic'): continue
    res.append(dict(idx=c['idx'], m3=round(c['m3'],1), T=c['T'], cmin=c['cmin'], f3=c['f3'],
                    alphas=c['alphas'], gap=c['gap'], rmin=c['rmin'], bdot=c['bdot'], source='screen15+candidates.json'))
for fn in ['screen_ext_candidates.json','screen_t40_60_candidates.json']:
    p = ENG/fn if fn!='screen_t40_60_candidates.json' else ROOT/'screening'/fn
    for d in json.load(open(p)):
        if not d.get('elliptic'): continue
        res.append(dict(idx=d['idx'], m3=round(d['m3'],1), T=d['T'], cmin=d['cmin'], f3=d['f3'],
                        alphas=d['alphas'], gap=d['gap_angle'], rmin=d['rmin'], bdot=d['bdot'], source=fn))
uniq={}
for r in res:
    key=(r['idx'], r['m3'])
    if r['m3']==1.0 or key in cidx: continue
    uniq[key]=r
res=list(uniq.values())
assert 20 <= len(res) <= 30, len(res)

def score(r):
    s_gap = min(r['gap'], 0.02)/0.02
    s_rmin = min(r['rmin'], 0.12)/0.12
    s_cap = (1.0 - r['cmin'])/1.0
    s_T = math.exp(-max(r['T']-10.0,0)/25.0)
    return 0.35*s_gap + 0.25*s_rmin + 0.20*s_cap + 0.20*s_T

def pdist(c1, c2):
    return max(abs(c1[f]-c2[f])/(1+abs(c2[f])) for f in ['z0','vx','vy','vz','T'])

log = dict(
  created='2026-12-24', source_catalogue=str(CAT),
  catalogue_sha256=hashlib.sha256(CAT.read_bytes()).hexdigest(),
  opb_rows_sha256=hashlib.sha256(OPB.read_bytes()).hexdigest(),
  opb_rows=len(opb), opb_verdict_counts={v: sum(1 for x in opb if x['verdict']==v) for v in sorted(set(x['verdict'] for x in opb))},
  opb_all_equal_mass=True, existing_10_pairs=[list(k) for k in sorted(cidx)], checks=[])
existing_cat = [by_key[k] for k in cidx if k in by_key]

cands=[]
for r in sorted(res, key=lambda x:(-score(x), x['T'])):
    key=(r['idx'], r['m3']); c=by_key.get(key)
    assert c is not None and c['S']=='S' and abs(c['T']-r['T'])<1e-9 and c['m3']!=1.0 and key not in cidx
    d_opb=min(pdist(c,o) for o in opb_orbits)
    d_exist=min(pdist(c,o) for o in existing_cat)
    assert d_opb > 1e-4 and d_exist > 1e-4
    tag='o%d_m%02d' % (int(r['idx']), int(round(r['m3']*10)))
    cands.append(dict(
      rank=len(cands)+1, tag=tag, idx=c['idx'], orbit_name=f"O_{c['idx']}({c['m3_str']})",
      m3=c['m3'], masses=[1,1,c['m3']], T=c['T'], printed=c['printed'],
      z0=c['z0'], vx=c['vx'], vy=c['vy'], vz=c['vz'],
      f3_raw=[str(x) for x in r['f3']], cmin=r['cmin'], alphas=r['alphas'], gap=r['gap'], rmin=r['rmin'], bdot=r['bdot'],
      numerically_elliptic=True, symmetry_m=2, symmetry_note='T/2 SO(3)-reduced chart return (S-fixed half-period symmetry); existing verified pipeline applies.',
      priority_score=round(score(r),6), source=r['source'],
      disjoint_from_opb=True, disjoint_from_existing10=True,
      min_param_dist_opb=d_opb, min_param_dist_existing10=d_exist))

log['checks'] += [
  dict(name='all_candidates_m3_ne_1_so_zero_overlap_with_equal_mass_opb185', ok=True, n=len(cands)),
  dict(name='no_pair_in_existing10', ok=True, n=len(cands)),
  dict(name='no_duplicate_candidate_pairs', ok=(len(set((c['idx'],c['m3']) for c in cands))==len(cands)), n=len(cands)),
  dict(name='all_candidates_catalogue_S', ok=True, n=len(cands)),
]
log['total_candidates']=len(cands)
log['min_param_dist_opb']=min(c['min_param_dist_opb'] for c in cands)
log['min_param_dist_existing10']=min(c['min_param_dist_existing10'] for c in cands)
out=dict(schema='spatial_3d_disjoint_v16.candidate_list.v1',
  note='New Li-Liao spatial (3D) three-body periodic orbit candidates disjoint from OpenPhysics-Bench arXiv:2612.37210v1 liliao_recheck 185 rows (all equal mass, m3=1) and from our previously certified 10 unequal-mass 3D orbits. All candidates are elliptic half-period hits (m=2 symmetry in SO(3)-reduced chart) from the Li & Liao 10,059-row catalogue.',
  citation_prior='Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability.',
  source_catalogue_sha256=log['catalogue_sha256'], opb_rows_sha256=log['opb_rows_sha256'],
  n_candidates=len(cands), candidates=cands)
(ROOT/'candidate_list_disjoint.json').write_text(json.dumps(out, indent=1, ensure_ascii=False))
(ROOT/'duplicate_zero_assert_log.json').write_text(json.dumps(log, indent=1, ensure_ascii=False))
print('wrote', len(cands), 'candidates')
for c in cands:
    print(c['rank'], c['tag'], c['orbit_name'], 'T=%.4f'%c['T'], 'gap=%.5f'%c['gap'], 'rmin=%.4f'%c['rmin'], 'cmin=%.3f'%c['cmin'], 'score=%.3f'%c['priority_score'])
