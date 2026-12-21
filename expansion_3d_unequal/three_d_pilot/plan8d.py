"""Plan of validated fixed steps along O9(1.0) in the 8D chart (plan8d).

Each step stores the exact dyadic centre p_k (8 chart components) and the
dyadic step h_k.  The step is chosen so that the validated time-tail bound
(valid8d: complex spatial disc of radius SPACE = 2e-4 around p_k +/- WIDTH,
Gronwall bootstrap at disc radius R_DISC = 0.01) is <= TOL, with h_k <= HMAX.

Checkpointed every 10 steps to plan8d_ckpt.json (atomic replace).
Target: t = T - 1e-12 (the final 1e-12 + crossing is handled by verify8d).
"""
from __future__ import annotations

import json
import os
import sys
import time

from flint import arb, ctx, fmpq

import valid8d as V8
import chart8d as C8
import local8d as L8
from frame8d import load_frame

BITS = 200
N = 30
M = 34
SPACE = arb("2e-5")
WIDTH = arb("1e-30")
HMAX = arb(fmpq(1, 128))
R_DISC = arb("0.01")
TOL = arb("1e-30")


def tail_from_E(c17, E, h, R, N, M):
    h = arb(h).abs_upper()
    R = arb(R).abs_upper()
    best = arb(0)
    for i in range(8):
        ci = c17[i]
        s = E[i] * (h / R) ** M
        for n in range(N, M):
            s = s + ci[n].abs_upper() * h ** n
        best = max(best, s.abs_upper())
    return best


def write_ckpt(obj):
    tmp = "plan8d_ckpt.json.tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f)
    os.replace(tmp, "plan8d_ckpt.json")


def make(budget=230.0, max_steps=None):
    t0 = time.time()
    ctx.prec = BITS
    F = load_frame(BITS, save=True)
    fr, T, x6star, E_energy = F["fr"], F["T"], F["x6star"], F["E"]
    y8s = F["y8star"]
    target = (T - arb("1e-12")).mid()
    if os.path.exists("plan8d_ckpt.json"):
        c = json.load(open("plan8d_ckpt.json"))
        steps = c["steps"]
        p = [arb(fmpq(s)) for s in c["p"]]
        t = arb(fmpq(c["t"])).mid()
        print("resumed at step", len(steps), "t=", float(t), flush=True)
    else:
        steps = []
        p = [v.mid() for v in y8s]
        t = arb(0)
    R = R_DISC
    while t < target:
        if max_steps is not None and len(steps) >= max_steps:
            print("max_steps reached", flush=True)
            write_ckpt(dict(steps=steps, p=[str(a.fmpq()) for a in p], t=str(t.fmpq()),
                            T=str(T), N=N, M=M, precision=BITS))
            return steps
        X = [a + V8.sym(WIDTH) for a in p]
        xbox = V8.complex_box(X, [SPACE] * 8, fr)
        c17, _ = V8.series_ext(xbox, fr, M)
        # adaptive disc radius
        Ruse = None
        Eg = None
        Rt = R
        while Rt >= arb("1e-5"):
            Eg, H, L, ok = V8.gronwall_enclose(c17, fr, Rt, M)
            if ok:
                Ruse = Rt
                break
            Rt = Rt / 2
        if Ruse is None:
            json.dump(dict(t=str(t.fmpq()), p=[str(a.fmpq()) for a in p]),
                      open("plan8d_fail.json", "w"))
            raise RuntimeError("gronwall failed at t=%s" % float(t))
        # bisection on dyadic h in (0, min(HMAX, Ruse)] with tail <= TOL
        lo = arb(0)
        hi = min(HMAX, Ruse)
        if tail_from_E(c17, Eg, hi, Ruse, N, M) > TOL:
            for _ in range(60):
                mid = ((lo + hi) / 2).mid()
                if tail_from_E(c17, Eg, mid, Ruse, N, M) <= TOL:
                    lo = mid
                else:
                    hi = mid
            h = lo
        else:
            h = hi
        rem = (target - t).mid()
        if h > rem:
            h = rem
        if h <= 0:
            break
        # point series to advance the centre
        c40, _ = V8.series_ext(p, fr, N + 10)
        pnext = [v.mid() for v in V8.evaluate_poly([c40[i] for i in range(8)], h, order=N + 10)]
        steps.append([[str(a.fmpq()) for a in p], str(h.fmpq())])
        p = pnext
        t = (t + h).mid()
        if len(steps) % 10 == 0 or os.environ.get("PLAN_VERBOSE"):
            write_ckpt(dict(steps=steps, p=[str(a.fmpq()) for a in p], t=str(t.fmpq()),
                            T=str(T), N=N, M=M, precision=BITS))
            print("step", len(steps), "t=", float(t), "h=", float(h), "elapsed", round(time.time() - t0, 1), flush=True)
        if time.time() - t0 > budget:
            write_ckpt(dict(steps=steps, p=[str(a.fmpq()) for a in p], t=str(t.fmpq()),
                            T=str(T), N=N, M=M, precision=BITS))
            print("budget reached; checkpoint saved", flush=True)
            return steps
    # finished: write plan and frame hash
    out = dict(
        ref="O9(1.0) Li & Liao 2025 (o9_refined.json)", bits=BITS, N=N, M=M,
        space="2e-5", width="1e-30", tol="1e-30",
        Hmax=float(HMAX), R_disc="0.01",
        T=str(T), target=str(target.fmpq()),
        steps=steps,
        end=[str(a.fmpq()) for a in p],
    )
    with open("plan8d.json", "w") as f:
        json.dump(out, f)
    if os.path.exists("plan8d_ckpt.json"):
        os.unlink("plan8d_ckpt.json")
    print("plan written:", len(steps), "steps", flush=True)
    return steps


if __name__ == "__main__":
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 230.0
    mx = int(sys.argv[2]) if len(sys.argv) > 2 else None
    make(budget, mx)
