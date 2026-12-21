import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq, arb_series, arb_mat
import frame8d, valid8d as V8, local8d as L8, chart8d as C8
plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]; fr = frame8d.load_frame(plan["bits"])["fr"]; N=plan["N"]
raw = plan["steps"][0]; p=[arb(fmpq(q)) for q in raw[0]]
X=[a+V8.sym(arb(plan["width"])) for a in p]
cbox,_=V8.series_ext(X,fr,N); B=[cbox[i] for i in range(8)]
ctx.cap=N
Xm=[L8.Multi([[arb_series(list(c[:N]))]]) for c in B]
for d in (1,2,3):
    for i,x in enumerate(Xm):
        if d==1: x.l.append([arb_series([arb(1 if j==i else 0)]) for j in range(L8.NMODES[1])])
        else: x.l.append([arb_series([arb(0)]) for _ in range(L8.NMODES[d])])
    stats={"mul":0,"conv_pairs":0,"add":0,"scalar":0,"power":0}
    o_mul=L8.Multi.__mul__
    def mul(self,o):
        if isinstance(o,L8.Multi):
            stats["mul"]+=1
            dd=max(len(self.l),len(o.l))-1
            a=self._pad(dd+1); b=o._pad(dd+1)
            for k in range(dd+1):
                for i in range(k+1):
                    if not a[i] or not b[k-i]: continue
                    for pairs in L8.TAY[(i,k-i)]:
                        stats["conv_pairs"]+=len(pairs)
        else: stats["scalar"]+=1
        return o_mul(self,o)
    L8.Multi.__mul__=mul
    o_pow=L8.Multi.power
    def power(self,k,u0=None):
        stats["power"]+=1; return o_pow(self,k,u0)
    L8.Multi.power=power
    t0=time.perf_counter(); G=L8.nonlinear8(Xm,fr); t1=time.perf_counter()
    print("d=",d,"time %.3f"%((t1-t0)), stats)
    L8.Multi.__mul__=o_mul; L8.Multi.power=o_pow
    ncol=L8.NMODES[d]
    if d==1:
        Gm=L8._matrices(G,d,N); A=Gm
        Y=[arb_mat(8,8,[int(i==j) for i in range(8) for j in range(8)])]
    else:
        Gm=L8._matrices(G,d,N); Y=[arb_mat(8,ncol)]
    for kk in range(N-1):
        z=A[kk] if d==1 else Gm[kk]
        for j in range(kk): z=z+A[j]*Y[kk-j]
        Y.append(z/(kk+1))
    if d<3:
        for i,x in enumerate(Xm): x.l[d]=[arb_series([w[i,j] for w in Y]) for j in range(ncol)]
