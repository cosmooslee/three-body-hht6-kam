import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, valid8d as V8, local8d as L8, chart8d as C8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
N, width, space = plan["N"], plan["width"], plan["space"]
M = N + 4
for k in [0, 1433]:
    raw = plan["steps"][k]
    p = [arb(fmpq(q)) for q in raw[0]]
    h = arb(fmpq(raw[1]))
    r = arb(width).abs_upper(); s = arb(space).abs_upper()
    t0=time.perf_counter()
    X = [a + V8.sym(r) for a in p]
    xbox = V8.complex_box(X, [s]*8, fr)
    c17,_ = V8.series_ext(xbox, fr, M)
    t1=time.perf_counter(); print(k, "series_ext xbox M=%d: %.2fs"%(M, t1-t0), flush=True)
    b,E,R_used = V8.tail_for_step(c17, fr, h, N, M)
    t2=time.perf_counter(); print(k, "tail_for_step: %.2fs"%(t2-t1), flush=True)
    cbox,_ = V8.series_ext(X, fr, N)
    t3=time.perf_counter(); print(k, "series_ext X N=%d: %.2fs"%(N, t3-t2), flush=True)
    B = [cbox[i] for i in range(8)]
    t3a=time.perf_counter()
    D0 = L8.fixed8(B, h, N, 3, fr)
    t3b=time.perf_counter(); print(k, "fixed8: %.2fs"%(t3b-t3a), flush=True)
    D = L8.inflate8(D0, b, s)
    V,_ = V8.series_ext(p, fr, N+14)
    t4=time.perf_counter(); print(k, "series_ext point N+14: %.2fs"%(t4-t3b), flush=True)
    Vc=[V[i] for i in range(8)]
    bc,_,_ = V8.tail_for_step(V, fr, h, N+10, N+14)
    t5=time.perf_counter(); print(k, "tail_for_step V: %.2fs"%(t5-t4), flush=True)
    print(k, "TOTAL piece8-like: %.2fs"%(time.perf_counter()-t0), flush=True)
