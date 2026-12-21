"""Validate the 8D chart chain, section crossings, Krawczyk fixed point (6D),
reversor S, and the T/2 S-fixed Krawczyk box; emit the validated 6D jet.

Port of expansion_3d_unequal/verify.py to the 8D SO(3)-reduced chart:
  state 8D = (a,b,c,pa,pb,pc,Z,phi), section b=0 (x.y=0), x6=(a,c,Z,pa,pc,phi).
The local-jet cache (cache8d.p*.jsonl) is trusted intermediate arithmetic.
"""
from __future__ import annotations

import hashlib
import json
import platform
import sys
from itertools import combinations_with_replacement
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq
import flint

import chart3d as C
import chart8d as C8
import local8d as L8
import valid8d as V8
import section8d as S8
import ringseries8 as RS
from ring6d import RingContext, RElem
from frame8d import load_frame, sha256

R6 = RingContext(6, 3)
mon = [list(combinations_with_replacement(range(6), d)) for d in range(4)]
modes_s = L8.modes
ids = (0, 2, 6, 3, 5, 7)       # x6 = (a, c, Z, pa, pc, phi) in the 8D state


def exponent(m):
    return tuple(m.count(j) for j in range(6))


ix = [[R6.index[exponent(m)] for m in ms] for ms in mon]
ZERO = (0,) * 6


def I(n):
    return arb_mat(n, n, [int(a == b) for a in range(n) for b in range(n)])


def col(x):
    return arb_mat(len(x), 1, x)


def mag(A):
    return max((x.abs_upper() for x in A.entries()), default=arb(0))


def norm(A):
    return max((sum((A[i, j].abs_upper() for j in range(A.ncols())), arb(0))
                for i in range(A.nrows())), default=arb(0))


def up(x):
    return arb(x).abs_upper()


def thin(x):
    y = arb(fmpq(x))
    assert y.is_exact(), "non-dyadic centre"
    return y


def exact_interval(x):
    assert x.is_finite(), "nonfinite export"
    return [str(x.lower().fmpq()), str(x.upper().fmpq())]


def table(A):
    return [[exact_interval(x) for x in row] for row in A.tolist()]


# ---------------------------------------------------------------- embeddings
def embed8_ring(x6, fr, E):
    """x6: 6 arb boxes/points -> 8 RElems (x6_i + delta_i variables in R6)."""
    rows = []
    for i, z in enumerate(x6):
        r = R6.const(z)
        r[ix[1][i]] = arb(1)
        rows.append(RElem(R6, r))
    return S8.embed8(rows, fr, E)


def layers(J):
    return [arb_mat([[x.v[k] for k in j] for x in J]) for j in ix[1:]]


def unlayer(q, D):
    Q = []
    for i, c in enumerate(q):
        x = R6.const(c)
        for j, A in enumerate(D, 1):
            for k, r in enumerate(ix[j]):
                x[r] = A[i, k]
        Q.append(RElem(R6, x))
    return Q


def build_products():
    tables = []
    for a, b in [(1, 1), (1, 2), (2, 1)]:
        tabs = []
        for m in mon[a + b]:
            tabs.append([
                (i, j)
                for i, x in enumerate(mon[a])
                for j, y in enumerate(mon[b])
                if tuple(sorted(x + y)) == m
            ])
        tables.append(tabs)
    return tables


T11, T12, T21 = build_products()


def convolution(x, y, tabs):
    return [sum((x[i] * y[j] for i, j in t), arb(0)) for t in tabs]


def nonlinear(D, H):
    """Composition of the 8-var local jet D with the 6-var chain jet H."""
    A, B, C = D
    V, W = H[0].tolist(), H[1].tolist()
    U = {m: convolution(V[m[0]], V[m[1]], T11) for m in modes_s[2]}
    V2 = arb_mat(list(U.values()))
    V3 = arb_mat([
        [x + y for x, y in zip(convolution(V[i], W[j], T12), convolution(W[i], V[j], T21))]
        for i, j in modes_s[2]
    ])
    W3 = arb_mat([convolution(U[i, j], V[k], T21) for i, j, k in modes_s[3]])
    return [None, B * V2, B * V3 + C * W3]


def carry(A, U, Z, forcing):
    V = A * U
    W = V.mid()
    B = W.inv()
    E = B * (V - W)
    out = []
    for (m, e), g in zip(Z, forcing):
        w = A * m
        if g is not None:
            w = w + g
        p = w.mid()
        out.append((p, e + E * e + B * (w - p)))
    return W, out


def recover(U, Z):
    return [m + U * e for m, e in Z]


def split(Y):
    return [(a.mid(), a - a.mid()) for a in Y]


# ------------------------------------------------------------------ landing
def landing8(X_box, fr, h, N=30, M=34, space="2e-5"):
    """Prove a transversal crossing of b=0 for every state in X_box within
    (0, h] (h may be a small window or a whole chain step)."""
    c8, _ = V8.series_ext(X_box, fr, N)
    c8 = c8[:8]
    xbox = V8.complex_box(X_box, [arb(space)] * 8, fr)
    c17, _ = V8.series_ext(xbox, fr, M)
    b, E, Ruse = V8.tail_for_step(c17, fr, h, N, M)

    def at(t):
        return [a + V8.sym(e) for a, e in zip(V8.evaluate_poly(c8, t, order=N), b)]

    J = arb(0).union(h)
    tube = at(J)
    f = C8.vecfield8_direct(tube, fr)[1]
    assert X_box[1] < 0 and at(h)[1] > 0 and f > 0, "final event bracket"
    for _ in range(8):
        c = J.mid()
        J = J.intersection(c - at(c)[1] / f)
    assert J.lower() > 0 and J.upper() < h, "final event isolation"
    out = at(J)
    assert out[1].contains(0) and f > 0, "final section"
    out[1] = arb(0)
    return J, out, c8, b, arb(space)


def event_jet8(q, D, fr):
    """q: landed state box (8 arb); D: 3 layers 8 x [6,21,56] (fixed-time jet
    at the event). Returns 6 RElem (x6 outputs) of the event map jet."""
    v = unlayer(q, D)
    S = RS.taylor_chart8(v, fr, 4)
    rate = S[1][1].v[0]
    assert rate > 0, "transversality"
    tau = RElem(R6)
    for d in range(1, 4):
        ev = RS.evaluate_ring(S, tau)
        g = ev[1]
        for k in ix[d]:
            tau.v[k] = -g.v[k] / rate
    out = RS.evaluate_ring(S, tau)
    assert all(x.contains(0) for x in out[1].v), "implicit event residual"
    return [out[i] for i in ids]


def S6_box(K, fr, F):
    """Interval enclosure of S6 on a box K (list of 6 arb)."""
    return S8.S6(K, fr, F["mu"], F["L0"], F["E"])


def krawczyk_check(P, qc, X, z, r, fr, F, label, shift=None):
    """Krawczyk test on the map jet P (6 outputs RElem at the landed centre qc).
    shift: constant vector subtracted from the map (e.g. 2*pi in phi for the
    half-period map on the cylinder)."""
    M = layers(P)[0]
    Cm = (M.mid() - I(6)).inv().mid()
    Ed = I(6) - Cm * (M - I(6))
    if shift is None:
        shift = [arb(0)] * 6
    Fv = col([S8.project8(qc)[i] - z[i] - shift[i] for i in range(6)])
    CF = Cm * Fv
    box = col([a - b for a, b in zip(X, z)])
    K = col(z) - CF + Ed * box
    rr = mag(K - col(z))
    KE = K.entries()
    print(label, "F", [float(x.mid()) for x in Fv.entries()], flush=True)
    print(label, "K-z", [float((KE[i]-z[i]).mid()) for i in range(6)], flush=True)
    try:
        sym = S6_box(KE, fr, F)
        sym_in = all(X[i].contains_interior(sym[i]) for i in range(6))
    except Exception as e:
        print("S6_box error", e)
        sym = [arb(0)]*6
        sym_in = False
    inside = all(X[i].contains_interior(KE[i]) for i in range(6))
    ok = (norm(Ed) < 1 and rr < r and inside and sym_in)
    print(label, "rr", float(rr), "CFmax", float(mag(CF)), "Edboxmax", float(mag(Ed * box)),
          "Cmax", float(mag(Cm)), "Fmax", float(mag(Fv)), flush=True)
    print(label, "K/r", float(rr / r), "norm(E)", float(norm(Ed)),
          "K in X", inside, "S6(K) in X", sym_in, "OK", ok, flush=True)
    return dict(
        K=table(K), C=table(Cm), F=table(Fv), CF=table(CF), defect=table(Ed),
        norm_upper=str(norm(Ed).fmpq()) if hasattr(norm(Ed), "fmpq") else str(norm(Ed)),
        K_ratio=str(up(rr / r)), K_ratio_float=float(rr / r),
        norm_float=float(norm(Ed)),
        K_inside=bool(inside), S6K_inside=bool(sym_in),
        M=table(M), S6K=[exact_interval(x) for x in sym],
        ok=bool(ok),
    )


def cache_stream(header):
    k = 0
    while Path(f"cache8d.p{k}.jsonl").exists():
        with open(f"cache8d.p{k}.jsonl") as f:
            h = json.loads(next(f))
            assert h == header, "cache provenance"
            for line in f:
                yield line
        k += 1
    assert k > 0, "cache missing"


def run(radius="1e-33", chain_width="1e-27"):
    raw = Path("plan8d.json").read_bytes()
    plan = json.loads(raw)
    ctx.prec = plan["bits"]
    F = load_frame(plan["bits"])
    fr, T, z, E_energy = F["fr"], F["T"], F["x6star"], F["E"]
    stream = cache_stream([hashlib.sha256(raw).hexdigest(), 3])
    width = arb(chain_width).abs_upper()
    steps = plan["steps"]
    r = arb(radius).upper()
    assert r > 0 and len(steps) > 0
    X = [a + V8.sym(r) for a in z]
    J0 = embed8_ring(X, fr, E_energy)
    p = col(list(map(thin, steps[0][0])))
    zc = [arb(x) for x in z]
    Jc = embed8_ring(zc, fr, E_energy)
    Z = split([col([a.v[0] for a in J0]) - p, col([a.v[0] for a in Jc]) - p] + layers(J0))
    U = I(8)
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
        h = thin(st[1])
        assert h > 0, "time order"
        D = [arb_mat(8, len(modes_s[j]), [L8.unpack(x) for x in L_]) for j, L_ in enumerate(layers_d, 1)]
        a_, b_, c_, mt = map(L8.unpack, diag)
        sep = min(sep, arb(tuple(dist)))
        tail = max(tail, up(mt))
        cur = recover(U, Z)
        local = max(mag(cur[0]), mag(cur[1]))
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
                events.append([exact_interval(t)[0], exact_interval(t + h)[1]])
                print("crossing", n, "at step", k, "t", float(t.mid()), "dir", 1 if sign > 0 else -1, flush=True)
                # T/2 S-fixed companion Krawczyk box (crossing inside [t, t+h])
                tm = float(t.mid())
                tm2 = float((t + h).mid())
                if half is None and tm <= frac <= tm2:
                    half_step = k
                    state_box = (p + cur[0]).entries()
                    centre_box = (p + cur[1]).entries()
                    NH, MH = plan["N"], plan["N"] + 4
                    tau, q_h, c8_h, b_h, s_h = landing8(state_box, fr, h, N=NH, M=MH)
                    tc, qc_h, *_ = landing8(centre_box, fr, h, N=NH, M=MH)
                    last = L8.inflate8(L8.fixed8(c8_h, tau, NH, 3, fr), b_h, s_h)
                    G = nonlinear(last, cur[2:])
                    jet_h = [last[0] * v if g is None else last[0] * v + g
                             for v, g in zip(cur[2:], G)]
                    P_h = event_jet8(q_h, jet_h, fr)
                    print("T/2 crossing at step", k, "t", tm, "tau", float(tau.mid()), flush=True)
                    shift = [arb(0), arb(0), arb(0), arb(0), arb(0), 2 * arb.pi()]
                    half = krawczyk_check(P_h, qc_h, X, z, r, fr, F, "T/2 Krawczyk", shift=shift)
                    half["step"] = k
                    half["time_bracket"] = [str(t), str(t + h)]
                    half["tau"] = str(tau)
        else:
            assert sign == prev, "inconsistent crossing"
        prev = sign
        pn = col(list(map(thin, steps[k + 1][0] if k + 1 < len(steps) else plan["end"])))
        residual = col([L8.unpack(v) for v in ys]) - pn
        U, Z = carry(D[0], U, Z, [residual, residual] + nonlinear(D, cur[2:]))
        p = pn
        t = t + h
        if (k + 1) % 250 == 0:
            rads = [float(max((arb(x.rad()).abs_upper() for x in blk.entries()), default=arb(0))) for blk in cur[2:]]
            vals = [float(max((x.abs_upper() for x in blk.entries()), default=arb(0))) for blk in cur[2:]]
            print("link", k + 1, "max deviation", float(maxdev), "frame", float(norm(U)),
                  "layers rad", rads, "val", vals, flush=True)
    state, centre, *jet = recover(U, Z)
    tau, q, c8, b, s = landing8((p + state).entries(), fr, arb("2e-12"))
    tc, qc, *_ = landing8((p + centre).entries(), fr, arb("2e-12"))
    last = L8.inflate8(L8.fixed8(c8, tau, plan["N"], 3, fr), b, s)
    G = nonlinear(last, jet)
    jet = [last[0] * v if g is None else last[0] * v + g for v, g in zip(jet, G)]
    P = event_jet8(q, jet, fr)
    print("crossings", n + 1, "maxdev", float(maxdev), "tail", float(tail),
          "T", float((t + tau).mid()), flush=True)
    shift_full = [arb(0), arb(0), arb(0), arb(0), arb(0), 4 * arb.pi()]
    final = krawczyk_check(P, qc, X, z, r, fr, F, "final Krawczyk", shift=shift_full)
    P1 = P
    sizes = [max((arb(a.v[k].rad()).abs_upper() for a in P1 for k in ls), default=arb(0)) for ls in ix[1:]]
    print("jet radii", [float(x) for x in sizes], flush=True)
    data = dict(
        row="O9(1.0)", steps=len(steps), prec=ctx.prec, N=plan["N"],
        space=plan["space"], box_width=plan["width"], chain_width=chain_width,
        centre=[exact_interval(a) for a in zc],
        X=list(map(exact_interval, X)),
        H=exact_interval(E_energy),
        period=exact_interval(t + tau),
        crossings=events + [exact_interval(t + tau)],
        C=final["C"], F=final["F"], CF=final["CF"], K=final["K"], defect=final["defect"],
        norm_upper=final["norm_upper"], K_ratio_upper=final["K_ratio"],
        K_ratio_float=final["K_ratio_float"], norm_float=final["norm_float"],
        K_inside=final["K_inside"], S6K_inside=final["S6K_inside"],
        S6K=final["S6K"], M=final["M"],
        half=half,
        max_link=exact_interval(maxdev),
        min_distance_fixed_chain=exact_interval(sep),
        time_tail_max=exact_interval(tail),
        radius=radius,
        jet_radii=[exact_interval(z_) for z_ in sizes],
        jet=[
            {"".join(map(str, m)): exact_interval(a.v[i]) for i, m in enumerate(R6.mons) if i}
            for a in P1
        ],
        python=platform.python_version(),
        flint=flint.__version__,
        backend=flint.__FLINT_VERSION__,
    )
    Path("jet8d.json").write_text(json.dumps(data, indent=1))
    return P1, data


if __name__ == "__main__":
    P, data = run(*sys.argv[1:])
