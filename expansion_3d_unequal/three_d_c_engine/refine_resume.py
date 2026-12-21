"""Resumable Gauss-Newton refinement wrapper for multi_pipeline.refine_cmd.

Same arithmetic and same outputs as multi_pipeline.refine_cmd (400-bit,
workers=1): it only caches each of the 6 residual / Jacobian-column
evaluations of one Gauss-Newton iteration in orbits/<tag>/refine_parts.json
so that a single iteration (6 x ~55 s) can span several short shell calls.

Usage: python3 refine_resume.py TAG [time_budget_seconds] [max_iters]
Writes orbits/<tag>/refined.json (and refined_ckpt.json while iterating).
"""
from __future__ import annotations

import json
import sys
import time

from flint import arb, ctx, arb_mat

import multi_pipeline as MP


def write_refined(tag, meta, p, hist, d):
    ctx.prec = MP.BITS_REF
    m3s = meta["m3"]
    m3 = arb(MP.fq(m3s))
    z0, vx, vy, vz, T = p
    y0 = MP.state_from_params(p, m3)
    r, v = MP.rv_from_jacobi12(y0, m3)
    abs2 = lambda a: a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
    Tkin = (abs2(v[0]) + abs2(v[1]) + abs2(v[2])) / 2
    U = (1 / arb(2)
         + 1 / ((r[0][0] - r[2][0]) ** 2 + (r[0][1] - r[2][1]) ** 2 + (r[0][2] - r[2][2]) ** 2).sqrt()
         + 1 / ((r[1][0] - r[2][0]) ** 2 + (r[1][1] - r[2][1]) ** 2 + (r[1][2] - r[2][2]) ** 2).sqrt())
    E = Tkin - U
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    L = [cross(r[0], v[0])[i] + cross(r[1], v[1])[i] + cross(r[2], v[2])[i] for i in range(3)]
    mu = (L[0] * L[0] + L[1] * L[1] + arb(L[2].abs_upper()) ** 2).sqrt()
    print(f"[{tag}] refined z0={MP.dec(z0, 30)} T={MP.dec(T, 30)}")
    out = dict(
        source=f"Li & Liao 2025 arXiv:2508.08568 O_{meta['idx']}({m3s}) m3={m3s}",
        bits=MP.BITS_REF, digits=MP.NDIG, order=MP.NORD, tol_exp=MP.TOL_EXP,
        masses=[1, 1, m3s], printed=meta["printed"],
        refined={k: MP.dec(v) for k, v in zip(("z0", "vx", "vy", "vz", "T"), p)},
        E=MP.dec(E, 60), L=[MP.dec(l, 60) for l in L], absL=MP.dec(mu, 60),
        hist=hist,
    )
    (d / "refined.json").write_text(json.dumps(out, indent=1))
    ckf = d / "refined_ckpt.json"
    if ckf.exists():
        ckf.unlink()
    print(f"[{tag}] wrote", d / "refined.json")


def main():
    tag = sys.argv[1]
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 250.0
    max_iters = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    t0 = time.time()
    reg = MP.load_registry()
    meta = reg[tag]
    m3s = meta["m3"]
    d = MP.odir(tag)
    ctx.prec = MP.BITS_REF
    statep = d / "refine_parts.json"
    if statep.exists():
        st = json.loads(statep.read_text())
        p = [arb(s) for s in st["p"]]
        hist = st["hist"]
        it = st["iter"]
        parts = st["parts"]
        print(f"[{tag}] resume: iter {it}, hist={[f'{x:.3e}' for x in hist]}, parts={len(parts)}/6", flush=True)
    else:
        ckf = d / "refined_ckpt.json"
        if ckf.exists():
            cc = json.loads(ckf.read_text())
            p = [arb(s) for s in cc["p"]]
            hist = cc.get("hist", [])
            print(f"[{tag}] start from refined_ckpt, hist={hist}", flush=True)
        else:
            p = [arb(s) for s in meta["printed"]]
            hist = []
        it = 0
        parts = []

    done = False
    while it < max_iters and not done:
        # remaining parts of this iteration
        while len(parts) < 6:
            if time.time() - t0 > budget - 70:
                st = dict(p=[str(x) for x in p], hist=hist, iter=it, parts=parts)
                statep.write_text(json.dumps(st))
                print(f"[{tag}] saved mid-iter {it}, parts={len(parts)}/6", flush=True)
                return int(time.time() - t0)
            k = len(parts) - 1
            base = [str(x) for x in p]
            if k < 0:
                args = (base, m3s, MP.NORD, MP.TOL_EXP)
            else:
                pp = [arb(s) for s in base]
                pp[k] = pp[k] + arb(10) ** (-50)
                args = ([str(x) for x in pp], m3s, MP.NORD, MP.TOL_EXP)
            tt = time.time()
            out = MP._res_job(args)
            parts.append(out[0])
            st = dict(p=[str(x) for x in p], hist=hist, iter=it, parts=parts)
            statep.write_text(json.dumps(st))
            print(f"[{tag}] iter {it} part {len(parts)}/6 ({'base' if k < 0 else f'col {k}'}) "
                  f"{time.time()-tt:.1f}s", flush=True)
        F = [arb(x) for x in parts[0]]
        f = max(abs(x) for x in F)
        hist.append(float(f))
        print(f"[{tag}] iter {it}: |F|={float(f):.3e} t={time.time()-t0:.0f}s", flush=True)
        if f < arb(10) ** (-70):
            done = True
        else:
            h = arb(10) ** (-50)
            J = [[(arb(parts[i + 1][r]) - F[r]) / h for r in range(6)] for i in range(5)]
            A = arb_mat(5, 5, [sum(J[i][r] * J[j][r] for r in range(6))
                               for i in range(5) for j in range(5)])
            b = [-sum(J[i][r] * F[r] for r in range(6)) for i in range(5)]
            dp = A.solve(arb_mat(5, 1, b))
            p = [p[i] + dp[i, 0] for i in range(5)]
            it += 1
            parts = []
            st = dict(p=[str(x) for x in p], hist=hist, iter=it, parts=parts)
            statep.write_text(json.dumps(st))
            (d / "refined_ckpt.json").write_text(json.dumps(dict(p=[str(x) for x in p], hist=hist)))
            continue
        if done:
            break
    if done or it >= max_iters:
        if statep.exists():
            statep.unlink()
        write_refined(tag, meta, p, hist, d)
    return int(time.time() - t0)


if __name__ == "__main__":
    raise SystemExit(main())
