"""Targeted step refinement for the 8D chart plan.

The validated cubic jet radius of the 2868-step N=40 chain grows in a few
clusters (profile radii_profile_n40.json); splitting those steps in two
halves reduces their local time-tail inflation b ~ h^N by 2^-40 and with it
the jet radii.  Unchanged steps reuse their cached pieces (same centre, h),
so only the sub-steps need computing.

Stages (checkpointed):
  1. build plan8d.json (backup original to plan8d_n40.json) and the origin
     mapping (origin.json);
  2. compute sub-step pieces into refine_new.jsonl (budget-limited);
  3. assemble the cache8d.p*.jsonl shards and delete old ones on success.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

from flint import arb, ctx, fmpq

import valid8d as V8
import local8d as L8

BITS = 200
N_TAIL = 50


def read_old_cache():
    lines = []
    k = 0
    while Path(f"cache8d.p{k}.jsonl").exists():
        with open(f"cache8d.p{k}.jsonl") as f:
            h = json.loads(next(f))
            for line in f:
                lines.append(line)
        k += 1
    assert len(lines) == 2868, len(lines)
    return lines


def select_steps(profile):
    n = len(profile) - 1
    inc3 = [profile[i + 1][3] - profile[i][3] for i in range(n)]
    inc2 = [profile[i + 1][2] - profile[i][2] for i in range(n)]
    sel = set()
    for i in range(n):
        if inc3[i] > 0.05 or inc2[i] > 1e-11:
            sel.add(i)
    return sorted(sel)


def stage_plan():
    prof = json.load(open("radii_profile_n40.json"))
    sel = select_steps(prof)
    print("split steps:", len(sel), flush=True)
    p = json.load(open("plan8d.json"))
    if not Path("plan8d_n40.json").exists():
        Path("plan8d_n40.json").write_text(json.dumps(p))
    ctx.prec = BITS
    from frame8d import load_frame
    fr = load_frame(BITS)["fr"]
    old = p["steps"]
    new_steps = []
    origin = []   # old index or -1
    half_key = []  # (parent, 0/1) for new
    sel_set = set(sel)
    for k, (pstr, hstr) in enumerate(old):
        if k not in sel_set:
            new_steps.append([pstr, hstr])
            origin.append(k)
            half_key.append(None)
        else:
            pk = [arb(fmpq(s)) for s in pstr]
            h = arb(fmpq(hstr))
            hh = (h / 2).mid()
            c, _ = V8.series_ext(pk, fr, N_TAIL)
            q = [v.mid() for v in V8.evaluate_poly([c[i] for i in range(8)], hh, order=N_TAIL)]
            new_steps.append([[str(a.fmpq()) for a in pk], str(hh.fmpq())])
            origin.append(-1)
            half_key.append([k, 0])
            new_steps.append([[str(a.fmpq()) for a in q], str(hh.fmpq())])
            origin.append(-1)
            half_key.append([k, 1])
            if len(new_steps) % 100 == 0:
                print("plan built", len(new_steps), flush=True)
    p["steps"] = new_steps
    p["refined_from"] = "plan8d_n40.json"
    p["split_old_steps"] = sel
    Path("plan8d.json").write_text(json.dumps(p))
    json.dump(dict(origin=origin, half_key=half_key, sel=sel), open("origin.json", "w"))
    print("new plan steps", len(new_steps), flush=True)


def stage_compute(workers=8, budget=270.0):
    from multiprocessing import Pool
    import build8d
    plan = json.load(open("plan8d.json"))
    org = json.load(open("origin.json"))
    origin, half_key = org["origin"], org["half_key"]
    done = {}
    if Path("refine_new.jsonl").exists():
        for line in open("refine_new.jsonl"):
            try:
                key, res = json.loads(line)
                done[tuple(key)] = res
            except Exception:
                pass
    jobs = []
    for j, (st, o, hk) in enumerate(zip(plan["steps"], origin, half_key)):
        if o < 0:
            key = tuple(hk)
            if key not in done:
                jobs.append((j, st, key))
    print("need", len(jobs), "sub-step pieces;", len(done), "already done", flush=True)
    if not jobs:
        return
    t0 = time.time()
    pa = plan["bits"] if "bits" in plan else plan["precision"]
    q = [(j, st, pa, plan["N"], plan["width"], plan["space"], 3) for j, st, key in jobs]
    keymap = [key for _, _, key in jobs]
    with Pool(workers, initializer=build8d.init_worker) as pool:
        it = pool.imap(build8d.work, q, 1)
        with open("refine_new.jsonl", "a") as f:
            for (j, st, key), res in zip(jobs, it):
                f.write(json.dumps([list(key), res], default=int) + "\n")
                f.flush()
                if (j % 25) == 0:
                    print("piece", j, round(time.time() - t0, 1), flush=True)
                if time.time() - t0 > budget:
                    print("budget reached", flush=True)
                    pool.terminate()
                    break
    print("chunk done", flush=True)


def stage_assemble():
    plan = json.load(open("plan8d.json"))
    raw = Path("plan8d.json").read_bytes()
    header = [hashlib.sha256(raw).hexdigest(), 3]
    org = json.load(open("origin.json"))
    origin, half_key = org["origin"], org["half_key"]
    done = {}
    for line in open("refine_new.jsonl"):
        key, res = json.loads(line)
        done[tuple(key)] = res
    old_lines = read_old_cache()
    # verify all sub-steps are done
    miss = [j for j, o in enumerate(origin) if o < 0 and tuple(half_key[j]) not in done]
    assert not miss, f"missing sub-steps {len(miss)}"
    SHARD = 1000
    for f in Path(".").glob("cache8d.p*.jsonl"):
        f.unlink()
    k = 0
    f = None
    cnt = 0
    for j, o in enumerate(origin):
        if cnt % SHARD == 0:
            if f is not None:
                f.close()
            k = cnt // SHARD
            f = open(f"cache8d.p{k}.jsonl", "w")
            f.write(json.dumps(header) + "\n")
        if o >= 0:
            line = old_lines[o]
        else:
            line = json.dumps(done[tuple(half_key[j])], default=int)
        obj = json.loads(line)
        obj[0] = j
        f.write(json.dumps(obj, default=int) + "\n")
        cnt += 1
    f.close()
    print("assembled", cnt, "steps; shards", k + 1, flush=True)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "plan":
        stage_plan()
    elif what == "compute":
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        b = float(sys.argv[3]) if len(sys.argv) > 3 else 270.0
        stage_compute(w, b)
    elif what == "assemble":
        stage_assemble()
