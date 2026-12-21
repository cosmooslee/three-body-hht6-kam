"""Add the extended (T >= 15) 3D candidates to orbits/registry.json.

Candidates selected from screen_ext_probe_15_40.json + screen_ext_candidates.json
(and the earlier screen15 candidates for O7(1.9)):
  o1_m15  O1(1.5)  T=17.859 : cmin 0.303, gap 0.01162, rmin 0.126
  o7_m19  O7(1.9)  T=10.607: cmin 0.177, gap 0.01949, rmin 0.0446 (from the old 15)
  o21_m07 O21(0.7) T=21.276: cmin 0.158, gap 0.02102, rmin 0.0606
  o13_m09 O13(0.9) T=19.003: cmin 0.265, gap 0.00395, rmin 0.122
  o6_m17  O6(1.7)  T=9.773 : cmin 0.399, gap 0.00382, rmin 0.188 (from the old 15)
  o36_m09 O36(0.9) T=31.731: cmin 0.229, gap 0.00684, rmin 0.0984 (4th extended threshold-passing row)
Existing entries are kept unchanged.
"""
import json
from pathlib import Path
import screen3d as S

HERE = Path(__file__).resolve().parent
cat = S.parse_catalogue()
ext = json.load(open(HERE / "screen_ext_candidates.json"))
old = json.load(open(HERE / "candidates.json"))
oldscr = {d["idx"]: d for d in []}

picks = [
    ("o1_m15", 1, 1.5, ext),
    ("o7_m19", 7, 1.9, old),
    ("o21_m07", 21, 0.7, ext),
    ("o13_m09", 13, 0.9, ext),
    ("o6_m17", 6, 1.7, old),
    ("o36_m09", 36, 0.9, ext),
]

regp = HERE / "orbits" / "registry.json"
reg = json.loads(regp.read_text())
for tag, idx, m3, src in picks:
    if tag in reg:
        print("exists", tag)
        continue
    r = [x for x in cat if x["idx"] == idx and abs(x["m3"] - m3) < 1e-12][0]
    d = [x for x in src if x["idx"] == idx and abs(x["m3"] - m3) < 1e-12][0]
    reg[tag] = dict(
        idx=idx, m3=("%.1f" % m3), T=r["T"],
        printed=[repr(r["z0"]), repr(r["vx"]), repr(r["vy"]), repr(r["vz"]), repr(r["T"])],
        f3_raw=["%.15g" % v for v in d["f3"]],
        cmin=d["cmin"], gap=d.get("gap_angle", d.get("gap")),
        rmin=d["rmin"], alphas=d.get("alphas"),
    )
    print(tag, reg[tag])
regp.write_text(json.dumps(reg, indent=1))
print("wrote", regp, "entries:", list(reg))
