"""Compare two local-jet caches (pilot cache8d vs C-engine cache) line by line.

usage: python compare_cache.py <prefixA dir> <prefixA> <prefixB dir> <prefixB> [--detail]
Reports, over all steps and all packed balls: identical count, worst relative
midpoint difference, worst relative radius difference, and the tail bound b
(diag[3]) comparison.
"""
import sys, json
from pathlib import Path
from flint import arb

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "three_d_pilot"
sys.path.insert(0, str(HERE))
import fast8d as F8

def stream(dirp, prefix):
    k = 0
    while (dirp / f"{prefix}.p{k}.jsonl").exists():
        with open(dirp / f"{prefix}.p{k}.jsonl") as f:
            f.readline()
            for line in f:
                yield json.loads(line)
        k += 1

def is_ball(t):
    return (isinstance(t, (list, tuple)) and len(t) == 2
            and isinstance(t[0], (list, tuple)) and isinstance(t[1], (list, tuple))
            and len(t[0]) == 2 and len(t[1]) == 2
            and all(isinstance(v, int) for v in list(t[0]) + list(t[1])))

def cmp_balls(A, B, st, path):
    if is_ball(A) and is_ball(B):
        a = F8.unpack(A); b = F8.unpack(B)
        st["n"] += 1
        if a.mid() == b.mid() and a.rad() == b.rad():
            st["exact"] += 1
        dm = abs(a.mid() - b.mid())
        sc = max(a.abs_upper(), b.abs_upper(), arb("1e-300"))
        st["wmid"] = max(st["wmid"], float((dm / sc).abs_upper()))
        st["maxabs_mid"] = max(st["maxabs_mid"], float(dm.abs_upper()))
        st["wrad"] = max(st["wrad"], float(abs(a.rad() - b.rad()).abs_upper()))
        # display agreement: relative midpoint diff <= 1e-45
        if float((dm / sc).abs_upper()) <= 1e-45:
            st["disp_same"] += 1
        if st["worst"] is None or float(dm.abs_upper()) > st["worst"][0]:
            st["worst"] = (float(dm.abs_upper()), path)
        return
    if isinstance(A, (list, tuple)) and isinstance(B, (list, tuple)):
        for i, (x, y) in enumerate(zip(A, B)):
            cmp_balls(x, y, st, path + "/%d" % i)

def main(dirA, preA, dirB, preB):
    def mk(): return dict(n=0, exact=0, disp_same=0, wmid=0.0, maxabs_mid=0.0, wrad=0.0, worst=None)
    ST = {"D": mk(), "yenc": mk(), "diag": mk()}
    st = mk()
    nb = 0
    tbA = []
    tbB = []
    dist_same = 0
    n = 0
    for i, (la, lb) in enumerate(zip(stream(Path(dirA), preA), stream(Path(dirB), preB))):
        n += 1
        assert la[0] == lb[0] == i
        for part, name in zip(range(1, 5), ("D", "yenc", "diag", "dist")):
            if name == "dist":
                if la[part] == lb[part]: dist_same += 1
                continue
            st = ST[name]
            cmp_balls(la[part], lb[part], st, f"step{i}/{name}")
    print("steps", n, "dist identical:", dist_same, "/", n)
    for name in ("D", "yenc", "diag"):
        st = ST[name]
        print("%-5s balls %7d exact %7d disp_same %7d  worst rel mid %.2e  max abs mid %.2e  worst abs rad %.2e  worstloc %s" % (
            name, st["n"], st["exact"], st["disp_same"], st["wmid"], st["maxabs_mid"], st["wrad"], st["worst"]))
    return ST

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
