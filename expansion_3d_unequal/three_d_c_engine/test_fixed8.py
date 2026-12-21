import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, valid8d as V8, local8d as L8, fast8d as F8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
frp = F8.fr_packed(fr)
N = plan["N"]
raw = plan["steps"][0]
p = [arb(fmpq(q)) for q in raw[0]]; h = arb(fmpq(raw[1]))
X = [a + V8.sym(arb(plan["width"])) for a in p]
cbox, _ = V8.series_ext(X, fr, N)
B = [cbox[i] for i in range(8)]

def cmp(A, Bm, label):
    n = len(A.entries()); ex = 0; wm = arb(0); wr = arb(0)
    for x, y in zip(A.entries(), Bm.entries()):
        if x.mid() == y.mid() and x.rad() == y.rad(): ex += 1
        sc = max(x.abs_upper(), y.abs_upper(), arb("1e-300"))
        wm = max(wm, (abs(x.mid()-y.mid())/sc).abs_upper())
        wr = max(wr, abs(x.rad()-y.rad()).abs_upper())
    print(label, "entries", n, "exact", ex, "worst rel mid", float(wm), "worst abs rad diff", float(wr))

for deg in (1, 2, 3):
    t0 = time.perf_counter(); Dc = F8.fixed8(B, fr, h, N, deg, frp=frp); t1 = time.perf_counter()
    Dp = L8.fixed8(B, h, N, deg, fr); t2 = time.perf_counter()
    print("deg %d: C %.3fs  py %.3fs  speedup %.2fx" % (deg, t1-t0, t2-t1, (t2-t1)/(t1-t0)))
    for i in range(deg):
        cmp(Dc[i], Dp[i], "  layer %d" % (i+1))
