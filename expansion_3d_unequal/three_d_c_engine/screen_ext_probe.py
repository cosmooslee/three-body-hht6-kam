"""Extended screening (T >= 15) of the Li & Liao (2025) 3D catalogue.

Step 1: half-period reduced-chart return probe (screen_half.probe) for all S
orbits with TMIN <= T < TMAX.  Step 2 (separate script): monodromy / Floquet
alphas / non-resonance gap / r_min / optimal sphere cap f3 for the hits.

Writes screen_ext_probe.json (list of dicts).
"""
import sys, json, time
from multiprocessing import Pool
import screen3d as S, screen_half as SH

TMIN = float(sys.argv[1]) if len(sys.argv) > 1 else 15.0
TMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
OUT = sys.argv[3] if len(sys.argv) > 3 else "screen_ext_probe.json"
NW = int(sys.argv[4]) if len(sys.argv) > 4 else 2

def job(r):
    try:
        d = SH.probe(r, 0.5)
        ok = d["dq"] < 1e-5 and d["dp"] < 1e-4 and d["dMrel"] < 1e-5
        return dict(**r, dq=float(d["dq"]), dp=float(d["dp"]), dMrel=float(d["dMrel"]),
                    half_ok=bool(ok))
    except Exception as e:
        return dict(**r, error=str(e), half_ok=False)

if __name__ == "__main__":
    rows = [r for r in S.parse_catalogue() if r["S"] == "S" and TMIN <= r["T"] < TMAX]
    print(f"S orbits {TMIN}<=T<{TMAX}: {len(rows)}", flush=True)
    t0 = time.time()
    out = []
    with Pool(NW) as p:
        for d in p.imap_unordered(job, rows, 1):
            out.append(d)
            if d.get("half_ok"):
                print("HIT O%d(%.1f) T=%.3f dq=%.1e dp=%.1e dM=%.1e" % (
                    d["idx"], d["m3"], d["T"], d["dq"], d["dp"], d["dMrel"]), flush=True)
    out.sort(key=lambda d: (d["m3"], d["T"]))
    json.dump(out, open(OUT, "w"), indent=1)
    hits = [d for d in out if d.get("half_ok")]
    print("done %.1fs; hits %d / %d" % (time.time() - t0, len(hits), len(out)), flush=True)
    for d in hits:
        print("  O%d(%.1f) T=%.3f" % (d["idx"], d["m3"], d["T"]))
