"""Disposable local-jet cache builder.

Port of `astra_delivery/HHT6/build.py` with resume: results already in
`cache{n}.jsonl` are kept, a truncated tail line is dropped, and only the
remaining steps are computed.  Cache files are trusted intermediate arithmetic
and are deleted after the run; they are never taken from an untrusted source.
"""

from kam.local import piece
import json, time, multiprocessing as mp, sys, hashlib
from pathlib import Path


def jobs(p, deg):
    return [
        (i, s, p["precision"], p["N"], p["width"], p["space"], deg)
        for i, s in enumerate(p["steps"])
    ]


def resume_point(path, header):
    """Number of complete, hash-valid result lines already in the cache."""
    if not path.exists():
        return 0
    lines = path.read_text().splitlines()
    if not lines or json.loads(lines[0]) != header:
        return 0
    good = 0
    for line in lines[1:]:
        try:
            json.loads(line)
            good += 1
        except Exception:
            break
    return good


def truncate(path, header, good):
    lines = path.read_text().splitlines()
    keep = [json.dumps(header)] + lines[1 : good + 1]
    path.write_text("".join(x + "\n" for x in keep))


if __name__ == "__main__":
    n = sys.argv[1]
    workers = int(sys.argv[2])
    deg = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    start = time.perf_counter()
    raw = Path("plan" + n + ".json").read_bytes()
    p = json.loads(raw)
    header = [hashlib.sha256(raw).hexdigest(), deg]
    path = Path(f"cache{n}.jsonl")
    done = resume_point(path, header)
    if done:
        truncate(path, header, done)
        print(n, "resume after", done, "cached steps", flush=True)
    todo = jobs(p, deg)[done:]
    if not todo:
        print(n, "complete", done, 0.0)
        raise SystemExit
    with mp.Pool(workers) as pool, open(path, "a") as f:
        if done == 0:
            print(json.dumps(header), file=f)
            f.flush()
        for j, result in enumerate(pool.imap(piece, todo, 2), done + 1):
            print(json.dumps(result, default=int), file=f)
            f.flush()
            if j % 100 == 0:
                print(n, j, len(todo) + done, time.perf_counter() - start, flush=True)
    print(n, "complete", len(todo) + done, time.perf_counter() - start)
