"""Generalized verify8d (validated 8D chart chain -> 6D Krawczyk -> jet) for any
orbit tag produced by multi_pipeline.py.

Reuses the helper functions of three_d_pilot/verify8d.py (imported, not modified).
"""
from __future__ import annotations

import hashlib
import json
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "three_d_pilot"
for q in (str(HERE), str(PILOT)):
    if q not in sys.path:
        sys.path.insert(0, q)

from flint import arb, arb_mat, ctx, fmpq  # noqa: E402
import flint  # noqa: E402

import chart3d as C  # noqa: E402
import chart8d as C8  # noqa: E402
import local8d as L8  # noqa: E402
import valid8d as V8  # noqa: E402
import section8d as S8  # noqa: E402
import ringseries8 as RS  # noqa: E402
from ring6d import RingContext, RElem  # noqa: E402
import verify8d as V8D  # noqa: E402
import multi_pipeline as MP  # noqa: E402

R6 = RingContext(6, 3)
mon = V8D.mon
modes_s = L8.modes
ids = (0, 2, 6, 3, 5, 7)
ix = V8D.ix
ZERO = V8D.ZERO


def cache_stream_g(dirp, prefix, header):
    k = 0
    while (dirp / f"{prefix}.p{k}.jsonl").exists():
        with open(dirp / f"{prefix}.p{k}.jsonl") as f:
            h = json.loads(next(f))
            assert h == header, "cache provenance"
            for line in f:
                yield line
        k += 1
    assert k > 0, "cache missing"


def _nshift(phi_val, zval):
    """nearest multiple of 2*pi for phi_val - zval"""
    q = (phi_val - zval) / (2 * arb.pi())
    return int(round(float(q.mid())))


def run_verify(tag, radius="1e-33", chain_width="1e-27", cache_prefix="cache", verbose=True):
    dirp = MP.odir(tag)
    raw = (dirp / "plan.json").read_bytes()
    plan = json.loads(raw)
    ctx.prec = plan["bits"]
    F = MP.load_frame_g(tag, plan["bits"])
    fr, T, z, E_energy = F["fr"], F["T"], F["x6star"], F["E"]
    header = [hashlib.sha256(raw).hexdigest(), 3]
    stream = cache_stream_g(dirp, cache_prefix, header)
    width = arb(chain_width).abs_upper()
    steps = plan["steps"]
    r = arb(radius).upper()
    assert r > 0 and len(steps) > 0
    X = [a + V8.sym(r) for a in z]
    J0 = V8D.embed8_ring(X, fr, E_energy)
    p = V8D.col(list(map(V8D.thin, steps[0][0])))
    zc = [arb(x) for x in z]
    Jc = V8D.embed8_ring(zc, fr, E_energy)
    Z = V8D.split([V8D.col([a.v[0] for a in J0]) - p, V8D.col([a.v[0] for a in Jc]) - p] + V8D.layers(J0))
    U = V8D.I(8)
    t = arb(0)
    n = 0
    sep = arb(100)
    maxdev = arb(0)
    tail = arb(0)
    events = []
    prev = 0
    half = None
    half_step = None
    frac = float(T) / 2.0
    for k, (st, line) in enumerate(zip(steps, stream)):
        idx, layers_d, ys, diag, dist = json.loads(line)
        assert idx == k and len(layers_d) == 3, "cache order"
        h = V8D.thin(st[1])
        assert h > 0, "time order"
        D = [arb_mat(8, len(modes_s[j]), [L8.unpack(x) for x in L_]) for j, L_ in enumerate(layers_d, 1)]
        a_, b_, c_, mt = map(L8.unpack, diag)
        sep = min(sep, arb(tuple(dist)))
        tail = max(tail, V8D.up(mt))
        cur = V8D.recover(U, Z)
        local = max(V8D.mag(cur[0]), V8D.mag(cur[1]))
        maxdev = max(local, maxdev)
        assert local <= width, f"chain link {k}, deviation {float(local)} > {float(width)}"
        sign = 1 if c_ > 0 else -1 if c_ < 0 else 0
        assert sign != 0, f"endpoint {k}"
        if k == 0:
            assert b_ > 0 and sign == 1, "initial section"
        elif a_.contains(0):
            assert b_ > 0 or b_ < 0, f"unresolved interior {k}"
            if sign != prev:
                assert sign * b_ > 0, "wrong direction"
                n += 1
                events.append([V8D.exact_interval(t)[0], V8D.exact_interval(t + h)[1]])
                if verbose:
                    print("crossing", n, "at step", k, "t", float(t.mid()), "dir", 1 if sign > 0 else -1, flush=True)
                tm = float(t.mid())
                tm2 = float((t + h).mid())
                if half is None and tm <= frac <= tm2:
                    half_step = k
                    state_box = (p + cur[0]).entries()
                    centre_box = (p + cur[1]).entries()
                    NH, MH = plan["N"], plan["N"] + 4
                    tau, q_h, c8_h, b_h, s_h = V8D.landing8(state_box, fr, h, N=NH, M=MH)
                    tc, qc_h, *_ = V8D.landing8(centre_box, fr, h, N=NH, M=MH)
                    last = L8.inflate8(L8.fixed8(c8_h, tau, NH, 3, fr), b_h, s_h)
                    G = V8D.nonlinear(last, cur[2:])
                    jet_h = [last[0] * v if g is None else last[0] * v + g
                             for v, g in zip(cur[2:], G)]
                    P_h = V8D.event_jet8(q_h, jet_h, fr)
                    if verbose:
                        print("T/2 crossing at step", k, "t", tm, "tau", float(tau.mid()), flush=True)
                    pr = S8.project8(qc_h)
                    nh = _nshift(pr[5], z[5])
                    shift = [arb(0), arb(0), arb(0), arb(0), arb(0), nh * 2 * arb.pi()]
                    half = V8D.krawczyk_check(P_h, qc_h, X, z, r, fr, F, "T/2 Krawczyk", shift=shift)
                    half["step"] = k
                    half["time_bracket"] = [str(t), str(t + h)]
                    half["tau"] = str(tau)
                    half["shift_n"] = nh
        else:
            assert sign == prev, "inconsistent crossing"
        prev = sign
        pn = V8D.col(list(map(V8D.thin, steps[k + 1][0] if k + 1 < len(steps) else plan["end"])))
        residual = V8D.col([L8.unpack(v) for v in ys]) - pn
        U, Z = V8D.carry(D[0], U, Z, [residual, residual] + V8D.nonlinear(D, cur[2:]))
        p = pn
        t = t + h
        if (k + 1) % 250 == 0 and verbose:
            rads = [float(max((arb(x.rad()).abs_upper() for x in blk.entries()), default=arb(0))) for blk in cur[2:]]
            vals = [float(max((x.abs_upper() for x in blk.entries()), default=arb(0))) for blk in cur[2:]]
            print("link", k + 1, "max deviation", float(maxdev), "frame", float(V8D.norm(U)),
                  "layers rad", rads, "val", vals, flush=True)
    state, centre, *jet = V8D.recover(U, Z)
    tau, q, c8, b, s = V8D.landing8((p + state).entries(), fr, arb("2e-12"))
    tc, qc, *_ = V8D.landing8((p + centre).entries(), fr, arb("2e-12"))
    last = L8.inflate8(L8.fixed8(c8, tau, plan["N"], 3, fr), b, s)
    G = V8D.nonlinear(last, jet)
    jet = [last[0] * v if g is None else last[0] * v + g for v, g in zip(jet, G)]
    P = V8D.event_jet8(q, jet, fr)
    if verbose:
        print("crossings", n + 1, "maxdev", float(maxdev), "tail", float(tail),
              "T", float((t + tau).mid()), flush=True)
    prf = S8.project8(qc)
    nf = _nshift(prf[5], z[5])
    shift_full = [arb(0), arb(0), arb(0), arb(0), arb(0), nf * 2 * arb.pi()]
    final = V8D.krawczyk_check(P, qc, X, z, r, fr, F, "final Krawczyk", shift=shift_full)
    P1 = P
    sizes = [max((arb(a.v[k].rad()).abs_upper() for a in P1 for k in ls), default=arb(0)) for ls in ix[1:]]
    if verbose:
        print("jet radii", [float(x) for x in sizes], flush=True)
    data = dict(
        row=tag, name=tag, steps=len(steps), prec=ctx.prec, N=plan["N"],
        space=plan["space"], box_width=plan["width"], chain_width=chain_width,
        centre=[V8D.exact_interval(a) for a in zc],
        X=list(map(V8D.exact_interval, X)),
        H=V8D.exact_interval(E_energy),
        period=V8D.exact_interval(t + tau),
        crossings=events + [V8D.exact_interval(t + tau)],
        C=final["C"], F=final["F"], CF=final["CF"], K=final["K"], defect=final["defect"],
        norm_upper=final["norm_upper"], K_ratio_upper=final["K_ratio"],
        K_ratio_float=final["K_ratio_float"], norm_float=final["norm_float"],
        K_inside=final["K_inside"], S6K_inside=final["S6K_inside"],
        S6K=final["S6K"], M=final["M"],
        half=half,
        max_link=V8D.exact_interval(maxdev),
        min_distance_fixed_chain=V8D.exact_interval(sep),
        time_tail_max=V8D.exact_interval(tail),
        radius=radius,
        jet_radii=[V8D.exact_interval(z_) for z_ in sizes],
        jet=[
            {"".join(map(str, m)): V8D.exact_interval(a.v[i]) for i, m in enumerate(R6.mons) if i}
            for a in P1
        ],
        python=platform.python_version(),
        flint=flint.__version__,
        backend=flint.__FLINT_VERSION__,
        shift_final_n=nf,
        shift_half_n=half.get("shift_n") if half else None,
    )
    (dirp / f"jet_{tag}.json").write_text(json.dumps(data, indent=1))
    return P1, data


if __name__ == "__main__":
    tag = sys.argv[1]
    P, data = run_verify(tag, *sys.argv[2:])
    ok = (data["K_ratio_float"] < 1.0 and data["norm_float"] < 1.0 and data["K_inside"]
          and data["S6K_inside"] and data["half"] and data["half"].get("ok"))
    print("verify", tag, "OK" if ok else "FAIL", "K/r", data["K_ratio_float"], "half ok", bool(data["half"] and data["half"].get("ok")))
