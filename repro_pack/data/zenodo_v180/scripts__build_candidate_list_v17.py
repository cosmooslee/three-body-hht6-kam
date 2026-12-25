#!/usr/bin/env python3
"""Build the v1.7.0 remaining-candidate list (19 rows left after v1.6.0) and the
zero-overlap assert log against OpenPhysics-Bench 185 rows + existing
spatial_3d 10 orbits + v1.6.0 3 certified orbits.

Reads only; does not modify spatial_3d_disjoint_v16/ or any earlier package.
"""
import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v17')
V16 = Path('/workspace/three-body-kam/spatial_3d_disjoint_v16')
CAT = Path('/workspace/three-body-kam/expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt')
OPB = Path('/workspace/downloads/opb_compare/opb_rows.json')
CERT = Path('/workspace/three-body-kam/paper3_3d_unequal/data/summary_orbits.json')
V16_TAGS = ['o6_m17', 'o3_m13', 'o2_m05']
V16_PAIRS = [(6, 1.7), (3, 1.3), (2, 0.5)]


def parse_catalogue():
    rows = []
    for line in CAT.read_text().splitlines():
        m = re.match(r'\s*O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])\s*$', line)
        if m:
            rows.append(dict(idx=int(m.group(1)), m3=float(m.group(2)), m3_str=m.group(2),
                             z0=float(m.group(3)), vx=float(m.group(4)), vy=float(m.group(5)),
                             vz=float(m.group(6)), T=float(m.group(7)), S=m.group(8),
                             printed=[m.group(3), m.group(4), m.group(5), m.group(6), m.group(7)]))
    return rows


def pdist(c1, c2):
    return max(abs(c1[f] - c2[f]) / (1 + abs(c2[f])) for f in ['z0', 'vx', 'vy', 'vz', 'T'])


cat = parse_catalogue()
assert len(cat) == 10059
by_key = {(r['idx'], round(r['m3'], 1)): r for r in cat}
eq_rows = [r for r in cat if r['m3'] == 1.0]
eq_rows.sort(key=lambda r: r['idx'])
assert len(eq_rows) == 1504

opb = json.load(open(OPB))['rows']
assert len(opb) == 185
opb_ids = [r['row'] for r in opb]
assert len(set(opb_ids)) == 185
opb_orbits = []
for r in opb:
    row = r['row']
    c = eq_rows[row - 1]
    assert c['S'] == 'S'
    opb_orbits.append(dict(row=row, verdict=r['verdict'], idx=c['idx'], m3=c['m3'],
                           z0=c['z0'], vx=c['vx'], vy=c['vy'], vz=c['vz'], T=c['T']))

cert10 = json.load(open(CERT))
cidx = {(o['idx'], round(o['m3'], 1)): o for o in cert10}
assert len(cidx) == 10

v16cl = json.load(open(V16 / 'candidate_list_disjoint.json'))
v16_by_tag = {c['tag']: c for c in v16cl['candidates']}
certified_v16 = [v16_by_tag[t] for t in V16_TAGS]
v16_pairs = {(c['idx'], round(c['m3'], 1)) for c in certified_v16}
assert v16_pairs == set(V16_PAIRS)

# remaining 19 = the 22 v1.6.0 candidates minus the 3 certified in v1.6.0
remaining = [c for c in v16cl['candidates'] if c['tag'] not in V16_TAGS]
assert len(remaining) == 19

# --- assert checks: zero overlap with OPB 185, existing 10, v1.6.0 3 ---
eq_pairs = {(r['idx'], 1.0) for r in opb_orbits}
checks = []


def add_check(name, ok, detail=None):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
    if not ok:
        raise AssertionError((name, detail))


pairs = [(c['idx'], round(c['m3'], 1)) for c in remaining]
assert len(set(pairs)) == len(pairs), 'duplicate candidate pairs'
add_check('all_candidates_m3_ne_1_so_zero_overlap_with_equal_mass_opb185',
          all(abs(c['m3'] - 1.0) > 1e-12 for c in remaining), len(remaining))
add_check('no_pair_in_opb185', len(set(pairs) & eq_pairs) == 0, 0)
add_check('no_pair_in_existing10', len(set(pairs) & set(cidx)) == 0, 0)
add_check('no_pair_in_v16_certified3', len(set(pairs) & v16_pairs) == 0, 0)
add_check('no_duplicate_candidate_pairs', len(set(pairs)) == len(remaining), len(remaining))
add_check('all_candidates_catalogue_S',
          all(by_key.get((c['idx'], round(c['m3'], 1)), {}).get('S') == 'S' for c in remaining), len(remaining))

existing_cat = [by_key[k] for k in cidx if k in by_key]
v16_cat = [by_key[(c['idx'], round(c['m3'], 1))] for c in certified_v16]

out_cands = []
min_d_opb = 1e9
min_d_ex = 1e9
min_d_v16 = 1e9
for rank, c in enumerate(sorted(remaining, key=lambda x: x['rank']), 1):
    key = (c['idx'], round(c['m3'], 1))
    k = by_key[key]
    assert k is not None and k['S'] == 'S' and abs(k['T'] - c['T']) < 1e-9
    d_opb = min(pdist(k, o) for o in opb_orbits)
    d_ex = min(pdist(k, o) for o in existing_cat)
    d_v16 = min(pdist(k, o) for o in v16_cat)
    assert d_opb > 1e-4 and d_ex > 1e-4 and d_v16 > 1e-4, (c['tag'], d_opb, d_ex, d_v16)
    min_d_opb = min(min_d_opb, d_opb)
    min_d_ex = min(min_d_ex, d_ex)
    min_d_v16 = min(min_d_v16, d_v16)
    nc = dict(c)
    nc['v16_rank'] = c['rank']
    nc['rank'] = rank
    nc['disjoint_from_v16'] = True
    nc['min_param_dist_opb'] = d_opb
    nc['min_param_dist_existing10'] = d_ex
    nc['min_param_dist_v16'] = d_v16
    out_cands.append(nc)

log = dict(
    created='2026-12-25',
    source_catalogue=str(CAT),
    catalogue_sha256=hashlib.sha256(CAT.read_bytes()).hexdigest(),
    opb_rows_sha256=hashlib.sha256(OPB.read_bytes()).hexdigest(),
    opb_rows=len(opb),
    opb_verdict_counts={v: sum(1 for x in opb if x['verdict'] == v) for v in sorted(set(x['verdict'] for x in opb))},
    opb_all_equal_mass=True,
    existing_10_pairs=[list(k) for k in sorted(cidx)],
    v16_certified_pairs=[list(k) for k in sorted(v16_pairs)],
    v16_certified_tags=V16_TAGS,
    checks=checks,
    total_candidates=len(out_cands),
    min_param_dist_opb=min_d_opb,
    min_param_dist_existing10=min_d_ex,
    min_param_dist_v16=min_d_v16,
)
out = dict(
    schema='spatial_3d_disjoint_v17.candidate_list.v1',
    note=('Remaining 19 Li-Liao spatial (3D) three-body periodic-orbit candidates (elliptic half-period hits, '
          'm=2 symmetry in the SO(3)-reduced chart) left after the v1.6.0 batch (o6_m17, o3_m13, o2_m05). '
          'All are disjoint from OpenPhysics-Bench arXiv:2612.37210v1 liliao_recheck 185 rows (equal mass), '
          'our previously certified 10 unequal-mass 3D orbits, and the v1.6.0 3 orbits.'),
    citation_prior='Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability.',
    source_catalogue_sha256=log['catalogue_sha256'],
    opb_rows_sha256=log['opb_rows_sha256'],
    n_candidates=len(out_cands),
    candidates=out_cands,
)
(ROOT / 'candidate_list_disjoint_v17.json').write_text(json.dumps(out, indent=1, ensure_ascii=False))
(ROOT / 'duplicate_zero_assert_log.json').write_text(json.dumps(log, indent=1, ensure_ascii=False))

# filter engine registry to the 19 remaining (keeps all fields)
regp = ROOT / 'engine' / 'three_d_c_engine' / 'orbits' / 'registry.json'
reg = json.loads(regp.read_text())
keep_tags = {c['tag'] for c in out_cands}
assert keep_tags <= set(reg), keep_tags - set(reg)
assert set(V16_TAGS) & keep_tags == set()
reg_new = {t: reg[t] for t in sorted(keep_tags, key=lambda t: [c['rank'] for c in out_cands if c['tag'] == t][0])}
regp.write_text(json.dumps(reg_new, indent=1))
print('wrote', len(out_cands), 'candidates; registry entries:', len(reg_new))
for c in out_cands:
    print(c['rank'], c['tag'], c['orbit_name'], 'm3=%.1f' % c['m3'], 'T=%.4f' % c['T'],
          'gap=%.6f' % c['gap'], 'rmin=%.4f' % c['rmin'], 'score=%.3f' % c['priority_score'],
          'dOPB=%.3f d10=%.3f dV16=%.3f' % (c['min_param_dist_opb'], c['min_param_dist_existing10'], c['min_param_dist_v16']))
