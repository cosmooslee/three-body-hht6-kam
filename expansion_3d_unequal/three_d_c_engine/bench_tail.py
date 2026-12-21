import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, valid8d as V8, local8d as L8, chart8d as C8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
N, width, space = plan["N"], plan["width"], plan["space"]
M = N + 4
k = 0
raw = plan["steps"][k]
p = [arb(fmpq(q)) for q in raw[0]]; h = arb(fmpq(raw[1]))
r = arb(width).abs_upper(); s = arb(space).abs_upper()
X = [a + V8.sym(r) for a in p]
xbox = V8.complex_box(X, [s]*8, fr)
t0=time.perf_counter(); c17,_ = V8.series_ext(xbox, fr, M); t1=time.perf_counter()
print("xbox series %.3f"%(t1-t0))
for i in range(3):
    t0=time.perf_counter(); H = V8.defect_bound(c17, fr, arb("0.01"), M); t1=time.perf_counter()
    print("defect_bound %.3f"%(t1-t0))
E,H,L,ok = V8.gronwall_enclose(c17, fr, arb("0.01"), M)
print("gronwall ok", ok)
t0=time.perf_counter(); b,E,Ru = V8.tail_for_step(c17, fr, h, N, M); t1=time.perf_counter()
print("tail_for_step total %.3f"%(t1-t0), "R", float(Ru), "max b", float(max(b)))
# count lip_matrix calls in gronwall
cnt=[0]
orig = V8.lip_matrix
def counting(centres, radii, fr):
    cnt[0]+=1; t=time.perf_counter(); res=orig(centres,radii,fr); print("  lip", cnt[0], "%.4f"%(time.perf_counter()-t)); return res
V8.lip_matrix = counting
E,H,L,ok = V8.gronwall_enclose(c17, fr, arb("0.01"), M)
print("gronwall calls to lip:", cnt[0])
V8.lip_matrix = orig
# series_ext durations
t0=time.perf_counter(); cbox,_=V8.series_ext(X, fr, N); t1=time.perf_counter(); print("arb series N=40 %.3f"%(t1-t0))
t0=time.perf_counter(); V,_=V8.series_ext(p, fr, N+14); t1=time.perf_counter(); print("arb series N=54 %.3f"%(t1-t0))
t0=time.perf_counter(); fixed=D0 = L8.fixed8([cbox[i] for i in range(8)], h, N, 1, fr); t1=time.perf_counter(); print("fixed8 deg1 %.3f"%(t1-t0))
t0=time.perf_counter(); fixed=L8.fixed8([cbox[i] for i in range(8)], h, N, 2, fr); t1=time.perf_counter(); print("fixed8 deg2 %.3f"%(t1-t0))
t0=time.perf_counter(); fixed=L8.fixed8([cbox[i] for i in range(8)], h, N, 3, fr); t1=time.perf_counter(); print("fixed8 deg3 %.3f"%(t1-t0))
