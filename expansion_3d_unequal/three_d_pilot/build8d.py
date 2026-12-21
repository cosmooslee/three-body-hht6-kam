"""Disposable local-jet cache builder for the 8D chart plan (build8d).

Port of expansion_3d_unequal/build.py: sharded jsonl cache with a header line
(plan sha256, degree), resume from completed lines, multiprocessing pool.
Trusted intermediate arithmetic only; verify8d re-checks everything.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import multiprocessing as mp
from pathlib import Path

SHARD = int(os.environ.get("CACHE_SHARD_STEPS", "1000"))
FR = None


def init_worker():
    global FR
    from frame8d import load_frame
    FR = load_frame(200)["fr"]


def work(job):
    import local8d as L8
    from flint import ctx
    ctx.prec = job[2]
    return L8.piece8(job, FR)


def jobs(p, deg):
    return [
        (i, s, p["bits"], p["N"], p["width"], p["space"], deg)
        for i, s in enumerate(p["steps"])
    ]


def shard_path(k):
    return Path(f"cache8d.p{k}.jsonl")


def scan(header):
    done, k = 0, 0
    while True:
        path = shard_path(k)
        if not path.exists():
            return done, k, 0
        lines = path.read_text().splitlines()
        if not lines or json.loads(lines[0]) != header:
            j = k
            while shard_path(j).exists():
                shard_path(j).unlink()
                j += 1
            return done, k, 0
        good = 0
        for line in lines[1:]:
            try:
                json.loads(line)
                good += 1
            except Exception:
                break
        if good < len(lines) - 1 or good < SHARD:
            keep = [json.dumps(header)] + lines[1:good + 1]
            path.write_text("".join(x + "\n" for x in keep))
            return done + good, k, good
        done += good
        k += 1


def main(workers=4, deg=3, budget=260.0, limit=None):
    start = time.perf_counter()
    raw = Path("plan8d.json").read_bytes()
    p = json.loads(raw)
    header = [hashlib.sha256(raw).hexdigest(), deg]
    done, k, in_shard = scan(header)
    if done:
        print("resume after", done, "cached steps", f"(shard {k}, {in_shard} lines)", flush=True)
    todo = jobs(p, deg)[done:]
    if limit is not None:
        todo = todo[:limit]
    if not todo:
        print("complete", done)
        return
    f = None
    if in_shard:
        f = open(shard_path(k), "a")
    with mp.Pool(workers, initializer=init_worker) as pool:
        it = pool.imap(work, todo, 1)
        for j, result in enumerate(it, done + 1):
            if f is None:
                if in_shard == 0:
                    with open(shard_path(k), "w") as h:
                        h.write(json.dumps(header) + "\n")
                f = open(shard_path(k), "a")
            print(json.dumps(result, default=int), file=f)
            f.flush()
            in_shard += 1
            if in_shard >= SHARD:
                f.close()
                f = None
                k += 1
                in_shard = 0
            if j % 25 == 0:
                print("step", j, len(todo) + done, round(time.perf_counter() - start, 1), flush=True)
            if budget is not None and time.perf_counter() - start > budget:
                print("budget reached at step", j, flush=True)
                pool.terminate()
                break
    if f is not None:
        f.close()
    print("done chunk", flush=True)


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    b = float(sys.argv[2]) if len(sys.argv) > 2 else 260.0
    lim = int(sys.argv[3]) if len(sys.argv) > 3 else None
    main(w, 3, b, lim)
