import sys, time, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, local8d as L8, local8d_fast as LF, fast8d as F8

plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]
fr = frame8d.load_frame(plan["bits"])["fr"]; frp = F8.fr_packed(fr)
N, width, space = plan["N"], plan["width"], plan["space"]

# read cache line 0 from p0
with open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/cache8d.p0.jsonl") as f:
    f.readline(); cached = [json.loads(f.readline())]
with open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/cache8d.p0.jsonl") as f:
    f.readline()
    lines = [f.readline() for _ in range(5)]
cached = [json.loads(x) for x in lines]

def pack_norm(x):
    if isinstance(x, (list, tuple)): return tuple(pack_norm(v) for v in x)
    return int(x)

for k in [0, 1, 2, 3, 4]:
    st = plan["steps"][k]
    job = (k, [st[0], st[1]], plan["bits"], N, width, space, 3)
    t0 = time.perf_counter(); res = LF.piece8(job, fr, frp=frp); t1 = time.perf_counter()
    # compare with cached
    c = cached[k]
    a = pack_norm(json.loads(json.dumps(res, default=int)))
    b = pack_norm(c)
    exact = (a == b)
    # compare ball fields numerically
    print("step", k, "C-fast piece8 %.2fs" % (t1 - t0), "exact-packed-match:", exact)
    if not exact:
        # find first differing part and quantify
        def cmp(x, y, path=""):
            if isinstance(x, tuple) and isinstance(y, tuple) and len(x)==len(y):
                for i,(xi,yi) in enumerate(zip(x,y)):
                    if xi!=yi: return cmp(xi,yi,path+"/%d"%i)
                return None
            return (path, x, y)
        d = cmp(a, b)
        print("   first diff at", d[0] if d else None)
        if d and isinstance(d[1], tuple) and len(d[1])==2:
            x1 = F8.unpack(d[1]); x2 = F8.unpack(d[2])
            print("   C:", str(x1)[:60]); print("   cache:", str(x2)[:60])
            print("   mid diff", float((x1.mid()-x2.mid()).abs_upper()), "rad diff", float((x1.rad()-x2.rad()).abs_upper()))
