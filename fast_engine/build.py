"""Generate the disposable local-jet cache for one row.

Fast engine: the cache is a binary stream of pickled step records instead of a
text ``cache{n}.jsonl`` whose every ball was written and re-parsed as decimal
JSON.  Writing and reading the 15 MB row-1 cache is no longer a measurable part
of the pipeline, and no float/JSON round trip sits between the local solver and
the chain verification.

The old text format stays available for interoperability with the original
engine:  ``python build.py 1 2 --jsonl`` produces a byte-compatible
``cache1.jsonl`` that the untouched ``verify.py`` of astra_delivery/HHT6 reads.

Only verify trusted, freshly built caches.
"""

import hashlib
import json
import multiprocessing as mp
import pickle
import sys
import time
from pathlib import Path

from kam.local import piece

MAGIC = b"HHT6FASTCACHE1\n"


def jobs(p, deg):
    return [
        (i, s, p["precision"], p["N"], p["width"], p["space"], deg)
        for i, s in enumerate(p["steps"])
    ]


def write_jsonl(path, raw, deg, results):
    with open(path, "w") as f:
        print(json.dumps([hashlib.sha256(raw).hexdigest(), deg]), file=f)
        for j, result in enumerate(results, 1):
            print(json.dumps(result, default=int), file=f)


def main(argv):
    n = argv[1]
    workers = int(argv[2])
    deg = int(argv[3]) if len(argv) > 3 and not argv[3].startswith("-") else 3
    want_jsonl = "--jsonl" in argv
    start = time.perf_counter()
    raw = Path("plan" + n + ".json").read_bytes()
    p = json.loads(raw)
    todo = jobs(p, deg)
    sha = hashlib.sha256(raw).hexdigest()
    header = {"magic": MAGIC.decode().strip(), "plan_sha256": sha, "deg": deg,
              "row": p["row"], "N": p["N"], "precision": p["precision"],
              "steps": len(todo)}

    if want_jsonl:
        with mp.Pool(workers) as pool:
            results = list(pool.imap(piece, todo, 8))
        write_jsonl(f"cache{n}.jsonl", raw, deg, results)
        print(n, "complete (jsonl)", len(todo), time.perf_counter() - start)
        return 0

    with mp.Pool(workers) as pool, open(f"cache{n}.bin", "wb") as f:
        f.write(MAGIC)
        pickle.dump(header, f, protocol=5)
        for j, result in enumerate(pool.imap(piece, todo, 8), 1):
            pickle.dump(result, f, protocol=5)
            if j % 100 == 0:
                print(n, j, len(todo), time.perf_counter() - start, flush=True)
    print(n, "complete", len(todo), time.perf_counter() - start)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
