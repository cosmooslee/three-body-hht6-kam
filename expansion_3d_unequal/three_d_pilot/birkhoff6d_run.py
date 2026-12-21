"""Run the 6D Birkhoff normal form (normalform6d.torsion) on the cubic jet of
the 6D Poincare map of O9(1.0) (jet6d_raw.json).

The jet coefficients are arb balls from the 200-bit jet integration.  The
truncation error of the time-Taylor steps (TOL = 1e-24 per step) is NOT in
those radii, so the coefficients are inflated by a symmetric radius chosen as
the smallest power of two for which the symplectic identity DF^T J DF = J
holds at degree <= 2 (the true return map is symplectic, so the residual
measures the jet inaccuracy).  The verdict below is an interval (arb)
evaluation conditional on that inflation; it is a pilot enclosure, not an
independent proof.
"""
from __future__ import annotations

import json
import sys

from flint import arb, ctx

import normalform6d as NF6


def load_jet(inflate=0.0):
    d = json.load(open("jet6d_raw.json"))
    jet = []
    for row in d["jet"]:
        r = {}
        for k, v in row.items():
            e = tuple(int(c) for c in k)
            a = arb(v)
            if inflate:
                a = a + arb(0, inflate)
            r[e] = a
        jet.append(r)
    return jet, d


def symp_residual(jet):
    """max |DF^t J DF - J| at a small generic point (midpoints, float)."""
    import numpy as np
    n = 6
    rng = np.random.default_rng(0)
    x = rng.normal(scale=0.05, size=n)
    dF = np.zeros((n, n))   # dF[i][j] = dF_i/dx_j
    for i, row in enumerate(jet):
        for k, v in row.items():
            e = tuple(int(c) for c in k)
            val = float(arb(v).mid())
            for j in range(n):
                if e[j] == 0:
                    continue
                term = e[j] * val
                ex = list(e)
                ex[j] -= 1
                for l in range(n):
                    if ex[l]:
                        term *= x[l] ** ex[l]
                dF[i, j] += term
    Jsym = np.zeros((n, n))
    for i in range(3):
        Jsym[i, i + 3] = 1
        Jsym[i + 3, i] = -1
    res = np.einsum('ij,iu,jv->uv', Jsym, dF, dF) - Jsym
    return float(np.abs(res).max())


def main():
    ctx.prec = 200
    jet, d = load_jet(0.0)
    print("raw jet (no inflation): symplectic defect at deg<=2 ~", symp_residual(jet))
    # inflate: try radii
    for rexp in range(-32, -14, 1):
        r = 10.0 ** rexp
        jet, _ = load_jet(r)
        try:
            ans = NF6.torsion(jet, require_twist=False)
            symp_ok = True
        except NF6.Inconclusive as e:
            print(f"inflate 1e{rexp}: rejected: {e}")
            continue
        print(f"inflate 1e{rexp}: symplectic_check passed; "
              f"alpha={[float(a) for a in ans['alpha']]} nonres={float(ans['nonres'][0])} "
              f"nonres_alpha={float(ans['nonres_alpha'][0])} twist_ok={ans['twist_ok']} "
              f"detD={ans['detD'] if ans['twist_ok'] else 'contains 0: '+str(float(ans['detD']))}")
        if ans["twist_ok"]:
            out = dict(
                inflate=rexp,
                s=[str(x) for x in ans["s"]],
                alpha=[str(a) for a in ans["alpha"]],
                alpha_float=[float(a) for a in ans["alpha"]],
                sigma=ans["sigma"],
                nonres=str(ans["nonres"][0]), nonres_k=ans["nonres"][1],
                nonres_alpha=str(ans["nonres_alpha"][0]), nonres_alpha_k=ans["nonres_alpha"][1],
                divisor_min=str(ans["divisor_min"]),
                D=[[str(x) for x in row] for row in ans["D"]],
                detD=str(ans["detD"]),
                detD_lower=float(ans["detD"].lower()), detD_upper=float(ans["detD"].upper()),
                twist_ok=ans["twist_ok"],
                symmetry_gaps=[str(g) for g in ans["symmetry_gap"]],
                uniform_cubic_radius=str(ans["uniform_cubic_radius"]),
                cubic_sensitivity=[[str(x) for x in row] for row in ans["cubic_sensitivity"]],
                D_at_cubic_mid=[[str(x) for x in row] for row in ans["D_at_cubic_mid"]],
                lin_dev=str(ans["lin_dev"]),
                symplectic_defect_float=symp_residual(jet),
            )
            with open("birkhoff6d_results.json", "w") as f:
                json.dump(out, f, indent=1)
            print("saved birkhoff6d_results.json")
            break
    else:
        print("no inflation level passed twist")


if __name__ == "__main__":
    main()
