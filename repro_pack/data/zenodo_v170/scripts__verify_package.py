#!/usr/bin/env python3
"""Re-verify the spatial_3d_disjoint_v17 package: zero-overlap assert log,
certificates (4 stages PASS), independent 235-bit verifier PASS, certificate
hash consistency. Writes verification_log.json."""
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v17')
CAT = Path('/workspace/three-body-kam/expansion_3d_unequal/data/initial-condition-of-3D-periodic-orbits.txt')
OPB = Path('/workspace/downloads/opb_compare/opb_rows.json')
CERT10 = Path('/workspace/three-body-kam/paper3_3d_unequal/data/summary_orbits.json')
V16 = Path('/workspace/three-body-kam/spatial_3d_disjoint_v16')
CERT_TAGS = json.loads((ROOT / 'certified_tags.json').read_text())['certified_tags']

checks = []


def add(name, ok, detail=None):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
    if not ok:
        print('FAIL', name, detail)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


cl = json.load(open(ROOT / 'candidate_list_disjoint_v17.json'))
dl = json.load(open(ROOT / 'duplicate_zero_assert_log.json'))
cands = cl['candidates']
add('candidate_count_15_30', 15 <= len(cands) <= 30, len(cands))
for ch in dl.get('checks', []):
    add('duplicate_log_' + ch['name'], ch.get('ok') is True, ch)
add('catalogue_sha256', sha(CAT) == cl['source_catalogue_sha256'], cl['source_catalogue_sha256'])
add('opb_rows_sha256', sha(OPB) == cl['opb_rows_sha256'], cl['opb_rows_sha256'])

cat = []
for line in CAT.read_text().splitlines():
    m = re.match(r'\s*O_\{(\d+)\}\(([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([SU])\s*$', line)
    if m:
        cat.append(dict(idx=int(m.group(1)), m3=float(m.group(2)), S=m.group(8)))
by = {(r['idx'], round(r['m3'], 1)): r for r in cat}
eq = [r for r in cat if r['m3'] == 1.0]
eq.sort(key=lambda r: r['idx'])
opb = json.load(open(OPB))['rows']
opb_pairs = {(eq[r['row'] - 1]['idx'], 1.0) for r in opb}
cert10 = {(o['idx'], round(o['m3'], 1)) for o in json.load(open(CERT10))}
v16cl = json.load(open(V16 / 'candidate_list_disjoint.json'))
v16_tags = ['o6_m17', 'o3_m13', 'o2_m05']
v16_pairs = {(c['idx'], round(c['m3'], 1)) for c in v16cl['candidates'] if c['tag'] in v16_tags}
pairs = {(c['idx'], round(c['m3'], 1)) for c in cands}
add('opb_185_all_equal_mass', all(p[1] == 1.0 for p in opb_pairs) and len(opb_pairs) == 185, len(opb_pairs))
add('candidates_all_m3_ne_1', all(abs(c['m3'] - 1.0) > 1e-12 for c in cands), None)
add('no_candidate_in_opb185', len(pairs & opb_pairs) == 0, len(pairs & opb_pairs))
add('no_candidate_in_existing10', len(pairs & cert10) == 0, len(pairs & cert10))
add('no_candidate_in_v16_3', len(pairs & v16_pairs) == 0, len(pairs & v16_pairs))
add('candidate_pairs_unique', len(pairs) == len(cands), len(pairs))
add('all_candidates_catalogue_S', all(by.get((c['idx'], round(c['m3'], 1)), {}).get('S') == 'S' for c in cands), None)

cert_summary = []
for tag in CERT_TAGS:
    d = ROOT / 'orbits' / tag
    cp = d / f'cert_{tag}.json'
    if not cp.exists():
        add(f'{tag}_cert_exists', False, str(cp))
        continue
    c = json.load(open(cp))
    add(f'{tag}_candidate_listed', any(x['tag'] == tag for x in cands), tag)
    add(f'{tag}_verdict_CERTIFIED', c.get('verdict') == 'CERTIFIED', c.get('verdict'))
    add(f'{tag}_four_stages_PASS', all(c['stages'][k]['verdict'] == 'PASS' for k in c['stages']),
        {k: v['verdict'] for k, v in c['stages'].items()})
    iv = c['stages']['1_existence'].get('independent_verifier', {})
    add(f'{tag}_independent_PASS', iv.get('verdict') == 'PASS', iv.get('verdict'))
    okh = True
    bad = []
    for fn, h in c.get('hashes', {}).items():
        p = d / fn
        if not p.exists() or sha(p) != h:
            okh = False
            bad.append(fn)
    add(f'{tag}_certificate_hashes_match', okh, bad)
    cert_summary.append(dict(
        tag=tag, name=c['orbit']['name'], m3=c['orbit']['masses'][2],
        verdict=c['verdict'], stages={k: v['verdict'] for k, v in c['stages'].items()},
        K_ratio_float=c['stages']['1_existence'].get('krawczyk_ratio_float'),
        half_K_ratio_float=c['stages']['1_existence'].get('half_period_FixS_box', {}).get('K_ratio_float'),
        radius=c['stages']['1_existence'].get('radius'),
        chain_width=c['stages']['1_existence'].get('chain_width'),
        independent_steps=iv.get('steps'), independent_K_ratio_float=iv.get('K_ratio_float'),
        independent_verdict=iv.get('verdict')))

add('certified_tags_unique', len(set(CERT_TAGS)) == len(CERT_TAGS), CERT_TAGS)

n_fail = sum(1 for c in checks if not c['ok'])
out = dict(status='PASS' if n_fail == 0 else 'FAIL', checks_total=len(checks), failures=n_fail,
           n_candidates=len(cands), n_certified=len(CERT_TAGS), certified=cert_summary,
           checks=checks,
           package_sha256={p: sha(ROOT / p) for p in
                           ['candidate_list_disjoint_v17.json', 'duplicate_zero_assert_log.json',
                            'README.md', 'RELEASE_NOTES_v1.7.0.md', 'ZENODO_v1.7.0_DRAFT.md']})
(ROOT / 'verification_log.json').write_text(json.dumps(out, indent=1, ensure_ascii=False))
print('VERIFY', out['status'], f"{len(checks) - n_fail}/{len(checks)} checks, certified={len(CERT_TAGS)}")
sys.exit(0 if n_fail == 0 else 1)
