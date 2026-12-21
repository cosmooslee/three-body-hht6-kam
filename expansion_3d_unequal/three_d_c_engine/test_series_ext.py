import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, acb, ctx, fmpq
import frame8d, valid8d as V8, fast8d as F8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
frp = F8.fr_packed(fr)
N = plan["N"]; M = N+4
raw = plan["steps"][0]
p = [arb(fmpq(q)) for q in raw[0]]
X = [a + V8.sym(arb(plan["width"])) for a in p]
xbox = V8.complex_box(X, [arb(plan["space"])]*8, fr)

def diff(A, B):
    """compare 17xN lists of balls: exact count, worst rel midpoint & rad diff"""
    n = exact = 0; wmid = arb(0); wr = arb(0); maxd=arb(0)
    for i in range(17):
        for k in range(N):
            a, b = A[i][k], B[i][k]
            n += 1
            dm = abs(a.mid() - b.mid()).abs_upper()
            dr = abs(a.rad() - b.rad()).abs_upper()
            if a.mid() == b.mid() and a.rad() == b.rad(): exact += 1
            rs = max(a.abs_upper(), b.abs_upper(), arb("1e-300"))
            wmid = max(wmid, (dm/rs).abs_upper())
            wr = max(wr, (dr/a.abs_upper() if a.abs_upper()>0 else dr).abs_upper())
    return n, exact, float(wmid), float(wr)

# arb point test
t0=time.perf_counter(); c_py = V8.series_ext(p, fr, N)[0]; t1=time.perf_counter()
c_c = F8.series_ext(p, fr, N); t2=time.perf_counter()
print("arb N=%d: py %.2f ms  C %.2f ms  x%.1f" % (N, (t1-t0)*1e3, (t2-t1)*1e3, (t1-t0)/(t2-t1)))
print("  arb compare:", diff(c_py[:17], c_c[:17]))
# acb box test
t0=time.perf_counter(); d_py = V8.series_ext(xbox, fr, M)[0]; t1=time.perf_counter()
d_c = F8.series_ext(xbox, fr, M); t2=time.perf_counter()
print("acb M=%d: py %.2f ms  C %.2f ms  x%.1f" % (M, (t1-t0)*1e3, (t2-t1)*1e3, (t1-t0)/(t2-t1)))
print("  acb compare:", diff(d_py[:17], d_c[:17]))
# spot print
for i in [0,6,13]:
    a=d_py[i][5]; b=d_c[i][5]
    print(i, str(a)[:70], "|", str(b)[:70], a.mid()==b.mid(), a.rad()==b.rad())
