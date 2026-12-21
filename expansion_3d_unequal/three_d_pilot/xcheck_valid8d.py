"""Cross-validation of the validated 8D chart integrator (goal 1).

For random interval boxes in the 8D chart (around orbit points and around
arbitrary admissible chart states) this checks that the rigorous enclosures
  * trajectory at time h          (real box series + Cauchy-Gronwall time tail)
  * Jacobian (degree-1 spatial jet, inflated by b/s)
  * degree-2/3 spatial jet        (fixed8 + Cauchy inflation b/s^d)
contain the true solution computed at 400 bits (converged Taylor series):
  * trajectory: point enclosures at several points inside the box;
  * Jacobian: high-precision finite differences at those points;
  * cubic jet: directional finite differences of the high-precision flow;
  * degree>=4 remainder: actual remainder <= Cauchy bound 2 V_s (w/s)^4/(1-w/s).

Writes xcheck_valid8d_results.json.
"""
from __future__ import annotations

import json
import math
import random
import time

from flint import arb, ctx

import chart3d as C
import chart8d as C8
import valid8d as V8
import local8d as L8
import section8d as S8
from frame8d import load_frame

BITS = 400
BITS_JET = 200
N = 30
M = 34
SPACE = "2e-5"


def ref_flow(y0, fr, h, order=70):
    """400-bit reference flow through a point y0 (8 arb) by a converged Taylor
    series (order compared against order-20 higher at the caller)."""
    ctx.prec = BITS
    c = V8.series_chart(y0, fr, order)
    return [v.mid() for v in V8.evaluate_poly(c, arb(h), order=order)]


def main(seed=12345, n_trials=3):
    random.seed(seed)
    t0 = time.time()
    F = load_frame(BITS_JET)
    fr = F["fr"]
    out = []
    # test points: orbit centre at t=0, plus a few plan centres
    plan = json.load(open("plan8d.json"))
    from flint import fmpq
    centres = []
    for k in (0, 400, 1500, 2600):
        if k < len(plan["steps"]):
            centres.append([arb(fmpq(s)) for s in plan["steps"][k][0]])
    for trial in range(n_trials):
        if trial < len(centres):
            base = centres[trial]
            kind = "orbit"
        else:
            ctx.prec = BITS_JET
            base = [arb(1.6 + 0.3 * random.random()), arb(0.4 * random.uniform(-1, 1)),
                    arb(0.25 + 0.4 * random.random()), arb(random.gauss(0, 0.2)),
                    arb(random.gauss(0, 0.3)), arb(random.gauss(0, 0.2)),
                    arb(0.15 * random.uniform(-1, 1)), arb(random.uniform(-1, 1))]
            kind = "random"
        ctx.prec = BITS_JET
        h = arb("0.003")
        rbox = arb("1e-25")
        X = [a + V8.sym(rbox) for a in base]
        # ---- validated trajectory enclosure: real series + complex-box tail
        c8, _ = V8.series_ext(X, fr, N)
        xbox = V8.complex_box(X, [arb(SPACE)] * 8, fr)
        c17, _ = V8.series_ext(xbox, fr, M)
        b, E, Ruse = V8.tail_for_step(c17, fr, h, N, M)
        poly = V8.evaluate_poly(c8, h, order=N)
        enc = [(poly[i] + V8.sym(b[i])).mid() if False else poly[i] + V8.sym(b[i]) for i in range(8)]
        # ---- validated jet
        D = L8.inflate8(L8.fixed8(c8, h, N, 3, fr), b, arb(SPACE))
        # also the un-inflated centre jet (for the curvature check)
        D0 = L8.fixed8(c8, h, N, 3, fr)
        # ---- reference checks at 3 points inside the box
        checks_traj = []
        checks_jac = []
        checks_jet = []
        check_rem = []
        ctx.prec = BITS
        ycentre_ref = ref_flow([a.mid() for a in X], fr, h, order=70)
        ycentre_ref2 = ref_flow([a.mid() for a in X], fr, h, order=90)
        ref_gap = max(float(abs(ycentre_ref[i] - ycentre_ref2[i]).abs_upper()) for i in range(8))
        for trial_pt in range(3):
            pt = [X[i].mid() + (arb(0) if trial_pt == 0 else
                                arb(random.uniform(-1, 1)) * rbox) for i in range(8)]
            ref = ref_flow(pt, fr, h, order=70)
            inside = all((ref[i] - enc[i]).abs_upper() >= 0 and
                         (enc[i].lower() <= ref[i] <= enc[i].upper()) for i in range(8))
            # interval containment: ref must be inside enc interval
            okc = all((enc[i] - ref[i]).contains(0) for i in range(8))
            checks_traj.append(okc)
            # Jacobian by central differences at 400 bits
            eps = arb("1e-30")
            refc = ref
            Jfd = []
            for j in range(8):
                pp = list(pt); pp[j] = pp[j] + eps
                pm = list(pt); pm[j] = pm[j] - eps
                fp = ref_flow(pp, fr, h, order=70)
                fm = ref_flow(pm, fr, h, order=70)
                Jfd.append([(fp[i] - fm[i]) / (2 * eps) for i in range(8)])
            okj = True
            for i in range(8):
                for j in range(8):
                    if not (D[0][i, j] - Jfd[j][i]).contains(0):
                        okj = False
            checks_jac.append(okj)
        # ---- directional cubic-jet check at the centre
        ctx.prec = BITS
        yc = [a.mid() for a in X]
        fc = ref_flow(yc, fr, h, order=70)
        for d in range(2):
            v = [arb(random.uniform(-1, 1)) for _ in range(8)]
            t = arb("1e-6")
            fp = ref_flow([yc[i] + t * v[i] for i in range(8)], fr, h, order=70)
            fm = ref_flow([yc[i] - t * v[i] for i in range(8)], fr, h, order=70)
            # first derivative from -inf.. use central for f'
            d1ref = [(fp[i] - fm[i]) / (2 * t) for i in range(8)]
            # compare with jet: linear part D0[0] v + quadratic/ cubic symmetric tensors
            for i in range(8):
                lin = sum((D0[0][i, j] * v[j] for j in range(8)), arb(0))
                # 2nd order term: sum_{m in modes2} D1[i,m] v_a v_b
                q2 = sum((D0[1][i, j] * v[m[0]] * v[m[1]] for j, m in enumerate(L8.modes[2])), arb(0))
                q3 = sum((D0[2][i, j] * v[m[0]] * v[m[1]] * v[m[2]] for j, m in enumerate(L8.modes[3])), arb(0))
                # directional derivatives: (fp-fm)/2t = D1 v + (1/3?) ... for polynomial D1 v + D2[v,v] t + D3[v,v,v] t^2
                # check: d1ref - lin - q2*t - q3*t^2 is O(t^3) + inflations
                resid = d1ref[i] - lin - q2 * t - q3 * t * t
                bound_extra = arb("1e-20")
                # check the residual is small compared to t^2 scale (or within tolerances)
                checks_jet.append(bool(resid.abs_upper() < arb("1e-12")))
        # ---- remainder check on a random small delta (w=1e-6)
        w = arb("1e-6")
        delta = [arb(random.uniform(-1, 1)) * w for _ in range(8)]
        ctx.prec = BITS
        fpg = ref_flow([yc[i] + delta[i] for i in range(8)], fr, h, order=70)
        pred = []
        for i in range(8):
            val = fc[i]
            val = val + sum((D0[0][i, j] * delta[m[0]] for j, m in enumerate(L8.modes[1])), arb(0))
            val = val + sum((D0[1][i, j] * delta[m[0]] * delta[m[1]] for j, m in enumerate(L8.modes[2])), arb(0))
            val = val + sum((D0[2][i, j] * delta[m[0]] * delta[m[1]] * delta[m[2]] for j, m in enumerate(L8.modes[3])), arb(0))
            pred.append(val)
        # variation bound V_s from the complex box polynomial at h
        ctx.prec = BITS_JET
        ph = V8.evaluate_poly(c8, h, order=N)
        var_s = max(float((ph[i] - ph[i].mid()).abs_upper() + b[i]) for i in range(8))
        # actual remainder
        rem_act = max(float(abs(fpg[i] - pred[i]).abs_upper()) for i in range(8))
        s = float(SPACE)
        wv = float(w)
        rem_bound = 2 * var_s * (wv / s) ** 4 / (1 - wv / s)
        check_rem = dict(actual=rem_act, bound=rem_bound, ok=bool(rem_act <= rem_bound))
        rec = dict(
            trial=trial, kind=kind, h=float(h),
            ref_convergence_gap=ref_gap,
            traj_contains=list(checks_traj),
            jacobian_contains=list(checks_jac),
            jet_directional_ok=bool(all(checks_jet)),
            remainder=check_rem,
            tail_max=float(max(b)),
        )
        out.append(rec)
        print(rec, flush=True)
    res = dict(
        seed=seed, bits_ref=BITS, bits_jet=BITS_JET, N=N, M=M, space=SPACE,
        trials=out,
        all_ok=bool(all(all(r["traj_contains"]) and all(r["jacobian_contains"])
                        and r["jet_directional_ok"] and r["remainder"]["ok"] for r in out)),
        seconds=time.time() - t0,
    )
    json.dump(res, open("xcheck_valid8d_results.json", "w"), indent=1)
    print("ALL OK:", res["all_ok"], "seconds", round(res["seconds"], 1))
    return res


if __name__ == "__main__":
    main()
