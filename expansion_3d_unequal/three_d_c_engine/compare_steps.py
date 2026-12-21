"""Compare C-fast piece8 vs the original (Python) piece8 / existing cache.

usage: python compare_steps.py [nsteps] [--py] [--out FILE]
For k = 0..nsteps-1: runs local8d.piece8 (original) and local8d_fast.piece8 (C),
times both, compares each against the stored cache8d line and against each other.
"""
import sys, time, json
from pathlib import Path
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, local8d as L8, local8d_fast as LF, fast8d as F8

PILOT = Path("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")

def unpack_tuple(t):
    """packed ball tuple -> list of arb (recursively for nested tuples)"""
    if isinstance(t, (list, tuple)):
        if len(t) == 2 and isinstance(t[0], (list, tuple)) and isinstance(t[1], (list, tuple)) \
           and len(t[0]) == 2 and len(t[1]) == 2 and all(isinstance(x, int) for x in list(t[0]) + list(t[1])):
            return F8.unpack(t)
        return [unpack_tuple(v) for v in t]
    return t

def ball_dev(a, b):
    """a, b arb: relative mid diff, rel rad diff, containment flags"""
    dm = abs(a.mid() - b.mid())
    sc = max(a.abs_upper(), b.abs_upper(), arb("1e-300"))
    return (dm / sc).abs_upper(), (abs(a.rad() - b.rad()) / (a.abs_upper() if a.abs_upper() > 0 else arb("1e-300"))).abs_upper()

def cmp_result(cres, p_ref):
    """walk two identically-shaped results; gather ball deviations"""
    st = dict(n=0, exact=0, wmid=0.0, wrad=0.0, c_in_ref=0, ref_in_c=0, c_both=0)
    def walk(x, y):
        if isinstance(x, (list, tuple)) and isinstance(y, (list, tuple)):
            if len(x) == 2 and isinstance(x[0], (list, tuple)) and isinstance(y[0], (list, tuple)) \
               and len(x[0]) == 2 and len(x[1]) == 2 and all(isinstance(v, int) for v in list(x[0]) + list(x[1])) \
               and all(isinstance(v, int) for v in list(y[0]) + list(y[1])):
                a = F8.unpack(x); b = F8.unpack(y)
                st["n"] += 1
                if a.mid() == b.mid() and a.rad() == b.rad(): st["exact"] += 1
                wm, wr = ball_dev(a, b)
                st["wmid"] = max(st["wmid"], float(wm)); st["wrad"] = max(st["wrad"], float(wr))
                if (b - b.mid()).abs_upper() <= a.rad() + 0: pass
                # containment: ref ball inside C ball (|b.mid - a.mid| + b.rad <= a.rad)
                st["ref_in_c"] += 1 if (abs(a.mid() - b.mid()) + b.rad()).abs_upper() <= a.rad() else 0
                st["c_in_ref"] += 1 if (abs(a.mid() - b.mid()) + a.rad()).abs_upper() <= b.rad() else 0
                st["c_both"] += 1 if (a.mid() == b.mid() and a.rad() <= b.rad()) else 0
                return
            for xi, yi in zip(x, y): walk(xi, yi)
    walk(cres, p_ref)
    return st

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 10
    run_py = "--py" in sys.argv
    out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else None
    plan = json.load(open(PILOT / "plan8d.json"))
    ctx.prec = plan["bits"]
    fr = frame8d.load_frame(plan["bits"])["fr"]; frp = F8.fr_packed(fr)
    N, width, space = plan["N"], plan["width"], plan["space"]
    # load cached lines
    cached = []
    kk = 0
    while len(cached) < n:
        with open(PILOT / f"cache8d.p{kk}.jsonl") as f:
            f.readline()
            for line in f:
                cached.append(json.loads(line))
                if len(cached) >= n: break
        kk += 1
    rows = []
    for k in range(n):
        st = plan["steps"][k]
        job = (k, [st[0], st[1]], plan["bits"], N, width, space, 3)
        t0 = time.perf_counter(); rc = LF.piece8(job, fr, frp=frp); tc = time.perf_counter() - t0
        row = dict(step=k, t_c=tc)
        sc = cmp_result(rc, cached[k])
        row["c_vs_cache"] = sc
        if run_py:
            t0 = time.perf_counter(); rp = L8.piece8(job, fr); tp = time.perf_counter() - t0
            row["t_py"] = tp
            row["py_vs_cache"] = cmp_result(rp, cached[k])
        rows.append(row)
        msg = "step %d: C %.2fs" % (k, tc)
        if run_py: msg += "  py %.2fs  speedup %.2fx" % (row["t_py"], row["t_py"] / tc)
        msg += "  [c vs cache: exact %d/%d  wmid %.2e  wrad %.2e]" % (sc["exact"], sc["n"], sc["wmid"], sc["wrad"])
        print(msg, flush=True)
    res = dict(steps=rows)
    if run_py:
        res["mean_t_c"] = sum(r["t_c"] for r in rows) / n
        res["mean_t_py"] = sum(r["t_py"] for r in rows) / n
        res["speedup"] = res["mean_t_py"] / res["mean_t_c"]
        print("mean: C %.3fs  py %.3fs  speedup %.2fx" % (res["mean_t_c"], res["mean_t_py"], res["speedup"]))
    if out:
        json.dump(res, open(out, "w"), indent=1)
