#!/usr/bin/env python3
"""Set up the 18D Krawczyk reference data for the 2nd orbit C4 fv=(1,1,1,1.4)
(the producer's "asym" system, run_asym_cert.py / asym_cert_arb.py).

Mirrors cert_setup_idx{N}.json for the idx* candidates:
  u0   : reference float vector (yref 16, tau0, delta0) used by the producer's gauge rows
         (producer fixed yref = u_asym_float2.npy[:16], tau0 = u_asym_float2[16]);
  fref : velocity-chart field at yref (float)
  gref : rotation generator at yref (float)
  wvec : 4th gauge direction (producer: dbg_w.npy[:16])
  drop : dropped G rows (producer DROP = (13, 14))

Writes cert_setup_c4.json (new file; no producer file is modified).
"""
import json
import numpy as np
from fractions import Fraction
from flint import fmpq


def fvel(y, mp):
    y = np.asarray(y, float)
    f = np.zeros(16)
    v = [y[8 + 2 * i:10 + 2 * i] for i in range(4)]
    sv = sum(mp[j] * v[j] for j in range(4))
    for i in range(4):
        f[2 * i:2 * i + 2] = v[i] + sv
    x = [y[2 * i:2 * i + 2] for i in range(4)]
    for i in range(4):
        r = np.linalg.norm(x[i])
        a = -x[i] / r ** 3
        for j in range(4):
            if j != i:
                d = x[j] - x[i]
                a = a + mp[j] * d / np.linalg.norm(d) ** 3
        f[8 + 2 * i:10 + 2 * i] = a
    return f


def gvec(y):
    g = np.zeros(16)
    for k in range(8):
        g[2 * k] = -y[2 * k + 1]
        g[2 * k + 1] = y[2 * k]
    return g


def main():
    rec = [r for r in json.load(open("candidate_stars.json")) if r["idx"] == 4][0]
    assert [round(x, 6) for x in rec["fv"]] == [1.0, 1.0, 1.0, 1.4], rec["fv"]
    mp = np.array(rec["mp"], float)
    u0 = np.load("u_asym_float2.npy").astype(float)          # 18 floats: yref(16), tau0, delta0
    yref = u0[:16]
    fref = fvel(yref, mp)
    gref = gvec(yref)
    wvec = np.load("dbg_w.npy").astype(float)[:16]
    out = dict(idx="c4", fv=rec["fv"], mp=mp.tolist(), u0=u0.tolist(), drop=[13, 14],
               wvec=wvec.tolist(), fref=fref.tolist(), gref=gref.tolist())
    json.dump(out, open("cert_setup_c4.json", "w"), indent=1)
    print("saved cert_setup_c4.json")
    # cross-check gauge residuals at the certified root u_asym_arb.json
    u = [fmpq(s) for s in json.load(open("u_asym_arb.json"))["u"]]
    fr = [Fraction(str(x)) for x in u[:16]]
    yr = [Fraction(float(x)) for x in u0[:16]]
    for nm, v in (("f", fref), ("g", gref), ("w", wvec)):
        s = sum((fr[i] - yr[i]) * Fraction(float(v[i])) for i in range(16))
        print("  <u-yref,%s> = %.3e" % (nm, float(s)))
    print("  tau - tau0 = %.3e" % float(Fraction(str(u[16])) - Fraction(float(u0[16]))))


if __name__ == "__main__":
    main()
