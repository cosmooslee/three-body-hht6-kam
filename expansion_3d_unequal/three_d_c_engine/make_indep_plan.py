"""Build an independently refined step plan for the multi-orbit independent
stage-1 verifier (indep_3d_multi.py).

The production plan (orbits/<tag>/plan.json) has steps up to h = 1/128.  Near
the close approach of the multi-orbit runs the local Lipschitz bound
||h Df||_inf of a single step reaches 33..47 (c ~ 0.04-0.06), so the crude
Gronwall factor exp(L) of the independent verifier inflates the step
enclosures (err = defect*exp(L)) and the tangent radii far beyond what the
claimed box radius r = 1e-29 can absorb in the Krawczyk / S6(K) test.

This script splits exactly the steps whose point-wise Lipschitz estimate
h * ||Df(y)||_inf exceeds LTARGET into 2^k equal dyadic substeps (nsub <= 16)
and builds proposals for the substeps with the verifier's own Taylor series
(candidates()).  All other steps keep the production proposal state.

Output: orbits/<tag>/plan_indep.json  (same schema as plan.json + refined_from).
Usage:  python3 make_indep_plan.py TAG [LTARGET]
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import indep_3d_multi as I
from flint import ctx

HERE = Path(__file__).resolve().parent


def jnorm_ball(y, fr_ball, mu_ball):
    """row-sum norm ||Df(y)||_inf at the point y (Ball inputs, radius ~0)."""
    one = I.c_ball(1)
    zero = one - one
    jets = []
    for i in range(8):
        g = [one if i == j else zero for j in range(8)]
        h = [[zero for _ in range(8)] for _ in range(8)]
        jets.append(I.Jet2(y[i], g, h))
    H = I.H8_generic(jets, I.c_ball, fr_ball, mu_ball)
    idx, sgn = I._signs()
    Jm = [[H.h[idx[i]][j] if sgn[i] > 0 else -H.h[idx[i]][j] for j in range(8)]
          for i in range(8)]
    return max(sum(x.bound() for x in row) / I.ONE for row in Jm)


def build(tag, ltarget=8.0, maxsplit=16, verbose=True):
    folder = HERE / "orbits" / tag
    ctx.prec = I.BITS
    ctx.cap = I.ORDER
    fr = I.load_frame(folder)
    I.init_worker(str(folder))
    fr_ball, fr_arb, fr_tm2, mu_ball, mu_arb, mu_tm2 = I._FR_CONST
    plan = json.loads((folder / "plan.json").read_text())
    states = [list(map(I.dyadic, s[0])) for s in plan["steps"]] + [list(map(I.dyadic, plan["end"]))]
    times = [I.dyadic(s[1]) for s in plan["steps"]]
    out_steps = []
    end_state = states[-1]
    nsplit = 0
    ck = folder / "plan_indep_ckpt.json"
    k0 = 0
    if ck.exists():
        cc = json.loads(ck.read_text())
        out_steps = cc["out_steps"]
        nsplit = cc["nsplit"]
        k0 = cc["k"]
        print(f"[{tag}] resume plan build at step {k0} out={len(out_steps)}", flush=True)
    for k in range(k0, len(times)):
        p, h = states[k], times[k]
        yb = [I.Ball(x) for x in p]
        jn = jnorm_ball(yb, fr_ball, mu_ball)
        lstep = (h / I.ONE) * jn
        nsub = 1
        while lstep / nsub > ltarget and nsub < maxsplit:
            nsub *= 2
        if nsub == 1:
            out_steps.append([[str(Q(x, I.ONE)) for x in p], str(Q(h, I.ONE))])
            if k == len(times) - 1:
                end_state = states[-1]      # original plan end
            continue
        nsplit += 1
        sub_h = h // nsub
        q = list(p)
        for j in range(nsub):
            out_steps.append([[str(Q(x, I.ONE)) for x in q], str(Q(sub_h, I.ONE))])
            P = I.candidates(q, sub_h, fr_arb, mu_arb)
            q = [z.at1().m for z in P]
            if k == len(times) - 1 and j == nsub - 1:
                end_state = q
        if verbose and nsplit <= 5:
            print(f"[{tag}] step {k}: h={h / I.ONE:.5g} L={lstep:.1f} -> {nsub} substeps", flush=True)
        if k % 20 == 0:
            ck.write_text(json.dumps(dict(k=k + 1, out_steps=out_steps, nsplit=nsplit)))
            if verbose:
                print(f"[{tag}] ... step {k}/{len(times)} out={len(out_steps)}", flush=True)
    out = dict(
        ref=f"{tag} independent refined plan (make_indep_plan.py)",
        bits=None, N=None, M=None, space=None, width=None, tol=None, Hmax=None, R_disc=None,
        T=plan["T"], target=plan["target"],
        refined_from="plan.json", ltarget=ltarget,
        steps=out_steps,
        end=[str(Q(x, I.ONE)) for x in end_state],
    )
    # keep numeric metadata fields copied for reference
    for key in ("bits", "N", "M", "space", "width", "tol", "Hmax", "R_disc"):
        out[key] = plan.get(key)
    (folder / "plan_indep.json").write_text(json.dumps(out))
    if ck.exists():
        ck.unlink()
    print(f"[{tag}] wrote plan_indep.json: {len(out_steps)} steps "
          f"(original {len(times)}, split {nsplit} steps)", flush=True)
    return out


if __name__ == "__main__":
    tag = sys.argv[1]
    lt = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
    build(tag, lt)
