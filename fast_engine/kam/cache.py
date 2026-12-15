"""Read the fast-engine binary step cache (build.py) or the original JSONL one.

The fast engine writes ``cache{n}.bin``: a magic line, one pickled header dict,
then one pickled step record per local step - exactly the tuple
``kam.local.piece`` returns, so no text decoding, no per-ball string parsing.
The original ``cache{n}.jsonl`` is still accepted when the binary file is
absent, so a cache produced by astra_delivery/HHT6 verifies unchanged.
"""

import json
import pickle
from pathlib import Path

MAGIC = b"HHT6FASTCACHE1\n"


class Cache:
    def __init__(self, path, sha, deg):
        self.path = path
        self.sha = sha
        self.deg = deg


def open_cache(row, plan_raw):
    """Return (header, iterator over step records)."""
    import hashlib

    sha = hashlib.sha256(plan_raw).hexdigest()
    binary = Path(f"cache{row}.bin")
    text = Path(f"cache{row}.jsonl")
    if binary.exists():
        f = open(binary, "rb")
        head = f.read(len(MAGIC))
        if head != MAGIC:
            f.close()
            raise RuntimeError("bad cache magic")
        hdr = pickle.load(f)

        def gen_bin():
            with f:
                while True:
                    try:
                        yield pickle.load(f)
                    except EOFError:
                        return

        return hdr, gen_bin()
    if text.exists():
        f = open(text)
        first = json.loads(next(f))
        hdr = {"plan_sha256": first[0], "deg": first[1], "format": "jsonl"}

        def gen_txt():
            with f:
                for line in f:
                    yield json.loads(line)

        return hdr, gen_txt()
    raise RuntimeError(f"no cache{row}.bin or cache{row}.jsonl")
