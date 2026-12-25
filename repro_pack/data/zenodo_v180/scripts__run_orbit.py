#!/usr/bin/env python3
"""Sequential, restart-safe pipeline runner for one spatial 3D orbit (v1.7.0).

Phases (each skipped when its output already exists):
  refine -> frame -> plan -> build -> verify -> finish -> indep_plan -> indep -> record

Usage:
  python3 run_orbit.py TAG --engine ENGINE_DIR --python PYTHON --workers 2 \
      --chunk 250 --tol 1e-30 [--indep-workers 1]

Designed to run detached (nohup) on VM or Mac mini M4; all subprocess output is
appended to <engine>/orbits/<TAG>/pipeline.log.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('tag')
p.add_argument('--engine', required=True)
p.add_argument('--python', default=sys.executable)
p.add_argument('--workers', type=int, default=2)
p.add_argument('--indep-workers', type=int, default=1)
p.add_argument('--indep-width', default=None)
p.add_argument('--indep-eps', default=None)
p.add_argument('--chunk', type=float, default=250.0)
p.add_argument('--tol', default='1e-30')
p.add_argument('--max-hours', type=float, default=12.0)
p.add_argument('--phases', default='refine,frame,plan,build,verify,finish,indep_plan,indep,record')
A = p.parse_args()

ENG = Path(A.engine).resolve()
OD = ENG / 'orbits' / A.tag
OD.mkdir(parents=True, exist_ok=True)
LOG = OD / 'pipeline.log'
T0 = time.time()
PY = A.python


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, 'a') as f:
        f.write(line + '\n')


def out_exists(name):
    return (OD / name).exists()


def run_logged(args, env_extra=None, timeout=None):
    """Run subprocess with stdout/stderr appended to LOG; return exit code."""
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    with open(LOG, 'a') as f:
        f.write('\n$ ' + ' '.join(str(x) for x in args) + '\n')
        f.flush()
        try:
            r = subprocess.run(args, cwd=str(ENG), stdout=f, stderr=subprocess.STDOUT,
                               env=env, timeout=timeout)
            f.write(f'\n[rc={r.returncode}]\n')
            return r.returncode
        except subprocess.TimeoutExpired:
            f.write('\n[timeout]\n')
            return 124


def budget_left():
    return (T0 + A.max_hours * 3600) - time.time()


# ---------------- phase implementations ----------------
def phase_refine():
    if out_exists('refined.json'):
        log('refine: exists, skip')
        return True
    log('refine: start')
    rc = run_logged([PY, '-u', 'multi_pipeline.py', 'refine', A.tag], timeout=7200)
    ok = out_exists('refined.json')
    log(f'refine: rc={rc} ok={ok}')
    return ok


def phase_frame():
    if out_exists('frame.json'):
        log('frame: exists, skip')
        return True
    log('frame: start')
    rc = run_logged([PY, '-u', 'multi_pipeline.py', 'frame', A.tag], timeout=1800)
    ok = out_exists('frame.json')
    log(f'frame: rc={rc} ok={ok}')
    return ok


def phase_plan():
    if out_exists('plan.json'):
        log('plan: exists, skip')
        return True
    n = 0
    while not out_exists('plan.json'):
        if budget_left() <= 0:
            return False
        n += 1
        log(f'plan: chunk {n}')
        rc = run_logged([PY, '-u', 'multi_pipeline.py', 'plan', A.tag, str(A.chunk)],
                        env_extra={'MULTI_PLAN_TOL': A.tol}, timeout=A.chunk + 120)
        if rc != 0 and not out_exists('plan.json'):
            log(f'plan: chunk rc={rc}')
            if rc not in (124,):
                time.sleep(5)
    steps = len(json.loads((OD / 'plan.json').read_text())['steps'])
    log(f'plan: DONE steps={steps}')
    return True


def count_cache():
    total = 0
    k = 0
    while True:
        f = OD / f'cache.p{k}.jsonl'
        if not f.exists():
            return total
        lines = f.read_text().splitlines()
        total += max(0, len(lines) - 1)
        k += 1


def phase_build():
    steps = len(json.loads((OD / 'plan.json').read_text())['steps'])
    n = 0
    while True:
        have = count_cache()
        if have >= steps:
            log(f'build: DONE {have}/{steps}')
            return True
        if budget_left() <= 0:
            return False
        n += 1
        log(f'build: chunk {n} ({have}/{steps})')
        run_logged([PY, '-u', 'multi_pipeline.py', 'build', A.tag, str(A.chunk), str(A.workers)],
                   timeout=A.chunk + 120)


def phase_verify():
    jet = f'jet_{A.tag}.json'
    if out_exists(jet):
        log('verify: exists, skip')
        return True
    log('verify: start')
    rc = run_logged([PY, '-u', 'verify_multi.py', A.tag], timeout=10800)
    ok = out_exists(jet)
    d = {}
    if ok:
        d = json.loads((OD / jet).read_text())
    log(f'verify: rc={rc} ok={ok} K/r={d.get("K_ratio_float")} half_ok={bool((d.get("half") or {}).get("ok"))}')
    return ok


def phase_finish():
    if out_exists(f'cert_{A.tag}.json'):
        log('finish: cert exists, skip')
        return True
    log('finish: start')
    rc = run_logged([PY, '-u', 'finish_multi.py', A.tag], timeout=10800)
    ok = out_exists(f'cert_{A.tag}.json')
    v = None
    if ok:
        c = json.loads((OD / f'cert_{A.tag}.json').read_text())
        v = c.get('verdict')
    log(f'finish: rc={rc} ok={ok} verdict={v}')
    return ok


def phase_indep_plan():
    if out_exists('plan_indep.json'):
        log('indep_plan: exists, skip')
        return True
    n = 0
    while not out_exists('plan_indep.json'):
        if budget_left() <= 0:
            return False
        n += 1
        log(f'indep_plan: chunk {n}')
        rc = run_logged([PY, '-u', 'make_indep_plan.py', A.tag], timeout=A.chunk + 30)
        log(f'indep_plan: chunk rc={rc}')
    d = json.loads((OD / 'plan_indep.json').read_text())
    log(f'indep_plan: DONE steps={len(d["steps"])}')
    return True


def phase_indep():
    if out_exists('independent1.json'):
        log('indep: exists, skip')
        return True
    n = 0
    while not out_exists('independent1.json'):
        if budget_left() <= 0:
            return False
        n += 1
        log(f'indep: chunk {n}')
        ia = [PY, '-u', 'indep_3d_multi.py', str(A.indep_workers),
              '--dir', f'orbits/{A.tag}',
              '--plan', f'orbits/{A.tag}/plan_indep.json']
        if A.indep_width:
            ia += ['--width', A.indep_width]
        if A.indep_eps:
            ia += ['--eps', A.indep_eps]
        ia += ['--budget', str(A.chunk)]
        rc = run_logged(ia, timeout=A.chunk + 180)
        log(f'indep: chunk rc={rc} complete={out_exists("independent1.json")}')
    ind = json.loads((OD / 'independent1.json').read_text())
    log(f'indep: DONE verdict={ind.get("verdict")} steps={ind.get("steps")} K/r={ind.get("K_ratio_float")}')
    return True


def phase_record():
    cert = OD / f'cert_{A.tag}.json'
    c = json.loads(cert.read_text())
    if 'independent_verifier' in c['stages']['1_existence']:
        log('record: already recorded, skip')
        return True
    code = ("import record_independent_multi as R; R.record(%r)" % A.tag)
    rc = run_logged([PY, '-u', '-c', code], timeout=600)
    c = json.loads(cert.read_text())
    ok = 'independent_verifier' in c['stages']['1_existence']
    log(f'record: rc={rc} ok={ok}')
    return ok


PHASES = [
    ('refine', phase_refine), ('frame', phase_frame), ('plan', phase_plan), ('build', phase_build),
    ('verify', phase_verify), ('finish', phase_finish), ('indep_plan', phase_indep_plan),
    ('indep', phase_indep), ('record', phase_record),
]

want = set(A.phases.split(','))
log(f'=== run_orbit {A.tag} start engine={ENG} workers={A.workers} indep_workers={A.indep_workers} tol={A.tol}')
for name, fn in PHASES:
    if name not in want:
        continue
    ok = fn()
    if not ok:
        log(f'=== run_orbit {A.tag} STOPPED at {name}')
        sys.exit(2)
log(f'=== run_orbit {A.tag} ALL PHASES DONE in {time.time()-T0:.1f}s')
