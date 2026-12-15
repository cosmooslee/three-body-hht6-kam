"""Disposable local-jet cache builder.

Port of `astra_delivery/HHT6/build.py` with resume: results already in
`cache{n}.jsonl` are kept, a truncated tail line is dropped, and only the
remaining steps are computed.  Cache files are trusted intermediate arithmetic
and are deleted after the run; they are never taken from an untrusted source.

Cache shards.  A single file is capped at `SHARD` step lines and continued in
`cache{n}.p{k}.jsonl`, because one orbit (row 212: 14 614 steps, 46 KB per line)
needs ~680 MB, above the 512 MB per-file limit of the batch environment.  Every
shard repeats the header line, so each one is self-describing; `verify.py`
reads the shards in order.  `CACHE_SHARD_STEPS` overrides the shard size.
"""

from kam.local import piece
import json, os, time, multiprocessing as mp, sys, hashlib
from pathlib import Path

SHARD = int(os.environ.get("CACHE_SHARD_STEPS", "4000"))


def jobs(p, deg):
    return [
        (i, s, p["precision"], p["N"], p["width"], p["space"], deg)
        for i, s in enumerate(p["steps"])
    ]


def shard_path(n, k):
    return Path(f"cache{n}.p{k}.jsonl")


def scan(n, header):
    """Completed steps, current shard index and lines already in it.

    The tail of the current shard is truncated to its valid prefix; a shard with
    a foreign header (another plan) drops itself and every later shard.
    """
    done, k = 0, 0
    while True:
        path = shard_path(n, k)
        if not path.exists():
            return done, k, 0
        lines = path.read_text().splitlines()
        if not lines or json.loads(lines[0]) != header:
            j = k
            while shard_path(n, j).exists():
                shard_path(n, j).unlink()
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
            keep = [json.dumps(header)] + lines[1 : good + 1]
            path.write_text("".join(x + "\n" for x in keep))
            return done + good, k, good
        done += good
        k += 1


if __name__ == "__main__":
    n = sys.argv[1]
    workers = int(sys.argv[2])
    deg = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    start = time.perf_counter()
    raw = Path("plan" + n + ".json").read_bytes()
    p = json.loads(raw)
    header = [hashlib.sha256(raw).hexdigest(), deg]
    done, k, in_shard = scan(n, header)
    if done:
        print(n, "resume after", done, "cached steps", f"(shard {k}, {in_shard} lines)", flush=True)
    todo = jobs(p, deg)[done:]
    if not todo:
        print(n, "complete", done, 0.0)
        raise SystemExit
    f = None
    if in_shard:
        f = open(shard_path(n, k), "a")
    with mp.Pool(workers) as pool:
        for j, result in enumerate(pool.imap(piece, todo, 2), done + 1):
            if f is None:
                if in_shard == 0:  # fresh shard: write its header first
                    with open(shard_path(n, k), "w") as h:
                        h.write(json.dumps(header) + "\n")
                f = open(shard_path(n, k), "a")
            print(json.dumps(result, default=int), file=f)
            f.flush()
            in_shard += 1
            if in_shard >= SHARD:
                f.close()
                f = None
                k += 1
                in_shard = 0
            if j % 100 == 0:
                print(n, j, len(todo) + done, time.perf_counter() - start, flush=True)
    if f is not None:
        f.close()
    print(n, "complete", len(todo) + done, time.perf_counter() - start)
