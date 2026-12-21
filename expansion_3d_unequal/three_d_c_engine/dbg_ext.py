import sys, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, valid8d as V8, fast8d as F8, chart8d as C8
plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
raw = plan["steps"][0]; p=[arb(fmpq(q)) for q in raw[0]]
N=8
a = V8.series_ext(p, fr, N)[0]
b = F8.series_ext(p, fr, N)
for k in range(1, N):
    bad=[]
    for i in range(17):
        ca, cb = a[i][k], b[i][k]
        same = (ca.mid()==cb.mid() and ca.rad()==cb.rad())
        if not same:
            bad.append((i, str(ca)[:40], str(cb)[:40]))
    print("k=",k,"ndiff",len(bad))
    if bad: 
        for x in bad[:6]: print("   ", x)
        break
# check Y0
Y0_py = C8.init_ext(p, fr)
Y0_c = [b[i][0] for i in range(17)]
print("Y0 same:", all(Y0_py[i].mid()==Y0_c[i].mid() and Y0_py[i].rad()==Y0_c[i].rad() for i in range(17)))
for i in range(17):
    if not (Y0_py[i].mid()==Y0_c[i].mid() and Y0_py[i].rad()==Y0_c[i].rad()):
        print("Y0 diff i=",i, str(Y0_py[i])[:60], "|", str(Y0_c[i])[:60])
