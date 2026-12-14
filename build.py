"""Generate disposable local-jet cache. Only verify trusted, freshly built caches."""

from kam.local import piece
import json, time, multiprocessing as mp, sys, hashlib
from pathlib import Path


def jobs(p, deg):
    return [
        (i, s, p["precision"], p["N"], p["width"], p["space"], deg)
        for i, s in enumerate(p["steps"])
    ]


if __name__ == "__main__":
    n = sys.argv[1]
    start = time.perf_counter()
    raw = Path("plan" + n + ".json").read_bytes()
    p = json.loads(raw)
    deg = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    todo = jobs(p, deg)
    with mp.Pool(int(sys.argv[2])) as pool, open(f"cache{n}.jsonl", "w") as f:
        print(json.dumps([hashlib.sha256(raw).hexdigest(), deg]), file=f)
        for j, result in enumerate(pool.imap(piece, todo, 2), 1):
            print(json.dumps(result, default=int), file=f)
            if j % 100 == 0:
                print(n, j, len(todo), time.perf_counter() - start, flush=True)
    print(n, "complete", len(todo), time.perf_counter() - start)
