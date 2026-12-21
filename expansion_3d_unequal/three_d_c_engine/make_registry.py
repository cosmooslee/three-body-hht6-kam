import json, screen3d as S
cands = json.load(open("candidates.json"))
cat = S.parse_catalogue()
pick = [(2,0.6), (2,1.4), (2,1.6), (4,2.0), (2,0.4)]
reg = {}
for idx, m3 in pick:
    r = [x for x in cat if x["idx"]==idx and abs(x["m3"]-m3)<1e-12][0]
    c = [x for x in cands if x["idx"]==idx and abs(x["m3"]-m3)<1e-12][0]
    tag = f"o{idx}_m{int(round(m3*10)):02d}"
    f3 = c["f3"]
    reg[tag] = dict(idx=idx, m3=("%.1f"%m3), T=r["T"],
                    printed=[repr(r["z0"]), repr(r["vx"]), repr(r["vy"]), repr(r["vz"]), repr(r["T"])],
                    f3_raw=["%.15g"%v for v in f3], cmin=c["cmin"], gap=c["gap"], rmin=c["rmin"],
                    alphas=c["alphas"])
    print(tag, reg[tag]["printed"], reg[tag]["f3_raw"], "cmin", round(c["cmin"],3), "gap", c["gap"], "rmin", c["rmin"])
json.dump(reg, open("orbits_registry.json","w"), indent=1) if False else None
import os
os.makedirs("orbits", exist_ok=True)
json.dump(reg, open("orbits/registry.json","w"), indent=1)
print("wrote orbits/registry.json")
