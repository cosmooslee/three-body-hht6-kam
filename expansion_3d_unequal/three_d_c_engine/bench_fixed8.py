import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq, arb_series, arb_mat
import frame8d, valid8d as V8, local8d as L8, chart8d as C8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]
N = plan["N"]
k=0
raw = plan["steps"][k]
p = [arb(fmpq(q)) for q in raw[0]]; h = arb(fmpq(raw[1]))
X = [a + V8.sym(arb(plan["width"])) for a in p]
cbox,_ = V8.series_ext(X, fr, N)
B = [cbox[i] for i in range(8)]

ctx.cap = N
Xm = [L8.Multi([[arb_series(list(c[:N]))]]) for c in B]
for d in range(1,4):
    t0=time.perf_counter()
    for i, x in enumerate(Xm):
        if d == 1:
            x.l.append([arb_series([arb(1 if j == i else 0)]) for j in range(L8.NMODES[1])])
        else:
            x.l.append([arb_series([arb(0)]) for _ in range(L8.NMODES[d])])
    t1=time.perf_counter()
    G = L8.nonlinear8(Xm, fr)
    t2=time.perf_counter()
    Gm = L8._matrices(G, d, N)
    t3=time.perf_counter()
    print("d=",d,"setup %.3f nonlinear8 %.3f _matrices %.3f"%(t1-t0,t2-t1,t3-t2))
    if d<3:
        # do recurrence to fill X layers
        ncol = L8.NMODES[d]
        if d==1:
            A = Gm; Y=[arb_mat(8,8,[int(i==j) for i in range(8) for j in range(8)])]
        else:
            Y=[arb_mat(8,ncol)]
        t4=time.perf_counter()
        for kk in range(N-1):
            z = A[kk] if d==1 else Gm[kk]
            for j in range(kk):
                z = z + A[j]*Y[kk-j]
            Y.append(z/(kk+1))
        t5=time.perf_counter()
        print("  recurrence %.3f"%(t5-t4))
        for i,x in enumerate(Xm):
            x.l[d] = [arb_series([w[i,j] for w in Y]) for j in range(ncol)]
        print("  fill %.3f"%(time.perf_counter()-t5))
    else:
        t4=time.perf_counter()
        Y=[arb_mat(8,120)]
        for kk in range(N-1):
            z = Gm[kk]
            for j in range(kk):
                z = z + Gm[j]*Y[kk-j]
            Y.append(z/(kk+1))
        print("  recurrence d=3 %.3f"%(time.perf_counter()-t4))
