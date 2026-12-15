"""Validate the chain, first returns, section derivative, Krawczyk test and C3 jet.

The local-jet cache is trusted intermediate arithmetic, not independent evidence.
Regenerate plan/cache with this package. Do not reuse old centred checkpoints.

Batch port of `astra_delivery/HHT6/verify.py`: the code is the delivered one,
with a single change — the crossing count is no longer read from the row table
`{1: 6, 2: 16, 6: 42}` but checked against an explicitly supplied expectation
(from the float survey), and otherwise recorded. Nothing else is altered."""

from flint import arb, arb_mat, ctx, fmpq
import flint
import json, sys, hashlib, platform
from pathlib import Path
from itertools import combinations_with_replacement
from kam.local import fixed, inflate, unpack, modes
from kam.ring import RingContext, RElem
from kam.algebra import RingL1, ArbL1, rhs_l1
from kam.series import Series, evaluate
from kam.tm_cauchy import top, up, symmetric, require, coefficient_tail
from plan import load

R4 = RingContext(4, 3)
L4 = RingL1(R4)
ids = (0, 1, 3, 4)
mon = [list(combinations_with_replacement(range(4), d)) for d in range(4)]


def exponent(m):
    return tuple(m.count(j) for j in range(4))


ix = [[R4.index[exponent(m)] for m in ms] for ms in mon]


def I(n):
    return arb_mat(n, n, [int(a == b) for a in range(n) for b in range(n)])


def col(x):
    return arb_mat(len(x), 1, x)


def mag(A):
    return top(A.entries())


def norm(A):
    return top(sum(A[i, j].abs_upper() for j in range(A.ncols())) for i in range(A.nrows()))


def thin(x):
    y = arb(fmpq(x))
    require(y.is_exact(), "non-dyadic centre")
    return y


def exact_interval(x):
    require(x.is_finite(), "nonfinite export")
    return [str(x.lower().fmpq()), str(x.upper().fmpq())]


def table(A):
    return [[exact_interval(x) for x in row] for row in A.tolist()]


def embed(y, H):
    rows = []
    for i, z in enumerate(y):
        r = R4.const(z)
        r[ix[1][i]] = arb(1)
        rows.append(RElem(R4, r))
    a, b, l, m = rows
    require(y[0] > 0 and y[1] > 0 and y[0] > y[1], "energy chart")
    one = L4.one()
    w = (H - l * l - m * m - l * m + one / a + one / b + one / (a - b)) / (
        one + (b / a) * (b / a) - b / a
    )
    require(w.v[0] > 0, "energy radicand")
    return [a, b, L4.zero(), l, m, L4.sqrt(w)]


def layers(q):
    return [arb_mat([[x.v[k] for k in j] for x in q]) for j in ix[1:]]


def unlayer(p, D):
    Q = []
    for i, c in enumerate(p):
        x = R4.const(c)
        for j, A in enumerate(D, 1):
            for k, r in enumerate(ix[j]):
                x[r] = A[i, k]
        Q.append(RElem(R4, x))
    return Q


def build_products():
    # Sparse multiplication tables for the nonlinear part of a composition.
    tables = []
    for a, b in [(1, 1), (1, 2), (2, 1)]:
        tabs = []
        for m in mon[a + b]:
            tabs.append(
                [
                    (i, j)
                    for i, x in enumerate(mon[a])
                    for j, y in enumerate(mon[b])
                    if tuple(sorted(x + y)) == m
                ]
            )
        tables.append(tabs)
    return tables


T11, T12, T21 = build_products()


def convolution(x, y, tabs):
    return [sum((x[i] * y[j] for i, j in t), arb(0)) for t in tabs]


def nonlinear(D, H):
    # No constant terms. H contains the incoming first three layers.
    A, B, C = D
    V, W = H[0].tolist(), H[1].tolist()
    U = {m: convolution(V[m[0]], V[m[1]], T11) for m in modes[2]}
    V2 = arb_mat(list(U.values()))
    V3 = arb_mat(
        [
            [x + y for x, y in zip(convolution(V[i], W[j], T12), convolution(W[i], V[j], T21))]
            for i, j in modes[2]
        ]
    )
    W3 = arb_mat([convolution(U[i, j], V[k], T21) for i, j, k in modes[3]])
    return [None, B * V2, B * V3 + C * W3]


def carry(A, U, Z, forcing):
    # Each column is z=m+Ue. Enclose all U^{-1} and rounding residuals.
    V = A * U
    W = V.mid()
    B = W.inv()
    E = B * (V - W)
    out = []
    for (m, e), g in zip(Z, forcing, strict=True):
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


def landing(X):
    # Prove a transversal final crossing for every state in X.
    h = arb("2e-12").upper()
    S = Series(ArbL1, 13).build(X)
    T, s = coefficient_tail(S, h, 10, 13, "1e-4")

    def at(t):
        return [a + symmetric(e) for a, e in zip(evaluate(S, t, 10), T)]

    J = arb(0).union(h)
    tube = at(J)
    f = rhs_l1(*tube, ArbL1)[2]
    require(X[2] < 0 and at(h)[2] > 0 and f > 0, "final event bracket")
    for _ in range(6):
        c = J.mid()
        J = J.intersection(c - at(c)[2] / f)
    require(J > 0 and J < h, "final event isolation")
    out = at(J)
    require(out[2].contains(0) and out[5] > 0, "final section")
    out[2] = arb(0)
    return J, out, S, T, s


def event_jet(q, D):
    # q is the actual landed state box. D is the fixed-time jet at the
    # true (unknown) event time. Re-expand the ODE there to degree three.
    v = unlayer(q, D)
    S = Series(L4, 4).build(v)
    rate = S.Y[2][1].v[0]
    require(rate > 0, "transversality")
    tau = L4.zero()
    for d in range(1, 4):
        g = evaluate(S, tau)[2]
        for k in ix[d]:
            tau.v[k] = -g.v[k] / rate
    out = evaluate(S, tau)
    require(all(x.contains(0) for x in out[2].v), "implicit event residual")
    return [out[i] for i in ids]


def cache_stream(row, header):
    """Step lines of the jet cache, in order, across the shards `cache{row}.p{k}.jsonl`.

    Every shard repeats the header line, which is checked against the plan hash;
    a single `cache{row}.jsonl` (the pre-shard layout) is still accepted.
    """
    k = 0
    while Path(f"cache{row}.p{k}.jsonl").exists():
        with open(f"cache{row}.p{k}.jsonl") as f:
            require(json.loads(next(f)) == header, "cache provenance")
            for line in f:
                yield line
        k += 1
    if k == 0:
        legacy = Path(f"cache{row}.jsonl")
        require(legacy.exists(), "cache missing")
        with legacy.open() as f:
            require(json.loads(next(f)) == header, "cache provenance")
            for line in f:
                yield line


def run(row, radius="1e-35", expected_crossings=None):
    raw = Path(f"plan{row}.json").read_bytes()
    plan = json.loads(raw)
    require(plan["row"] == row, "plan row")
    ctx.prec = plan["precision"]
    stream = cache_stream(row, [hashlib.sha256(raw).hexdigest(), 3])
    width = thin(plan["width"])
    steps = plan["steps"]
    require(width > 0 and len(steps) > 0, "empty plan")
    x, y, Tcat, _ = load(row)
    H = 3 * (x * x + y * y) - arb(5) / 2
    z = [arb(2), arb(1), x.mid(), (-2 * x).mid()]
    r = arb(radius).upper()
    require(r > 0, "box radius")
    X = [a + symmetric(r) for a in z]
    J = embed(X, H)
    p = col(list(map(thin, steps[0][0])))
    Z = split([col([a.v[0] for a in J]) - p, col([a.v[0] for a in embed(z, H)]) - p] + layers(J))
    U = I(6)
    t = arb(0)
    n = 0
    sep = arb(100)
    maxdev = arb(0)
    tail = arb(0)
    events = []
    prev = 0
    for k, (st, line) in enumerate(zip(steps, stream, strict=True)):
        idx, layers_d, ys, diag, dist = json.loads(line)
        require(idx == k and len(layers_d) == 3, "cache order")
        h = thin(st[1])
        require(h > 0, "time order")
        D = [arb_mat(6, len(modes[j]), [unpack(x) for x in L]) for j, L in enumerate(layers_d, 1)]
        a, b, c, mt = map(unpack, diag)
        sep = min(sep, arb(tuple(dist)))
        tail = max(tail, up(mt))
        cur = recover(U, Z)
        local = max(mag(cur[0]), mag(cur[1]))
        maxdev = max(local, maxdev)
        require(local <= width, f"chain link {k}, deviation {local}, allowed {width}")
        # Endpoints must be strictly separated from zero. Any possible zero
        # in a step requires the derivative to have a fixed certified sign.
        sign = 1 if c > 0 else -1 if c < 0 else 0
        require(sign != 0, f"endpoint {k}")
        if k == 0:
            require(b > 0 and sign == 1, "initial section")
        elif a.contains(0):
            require(b > 0 or b < 0, f"unresolved interior {k}")
            if sign != prev:
                require(sign * b > 0, "wrong direction")
                n += 1
                events.append([exact_interval(t)[0], exact_interval(t + h)[1]])
        else:
            require(sign == prev, "inconsistent crossing")
        prev = sign
        pn = col(list(map(thin, steps[k + 1][0] if k + 1 < len(steps) else plan["end"])))
        residual = col([unpack(v) for v in ys]) - pn
        U, Z = carry(D[0], U, Z, [residual, residual] + nonlinear(D, cur[2:]))
        p = pn
        t = t + h
        if (k + 1) % 500 == 0:
            print(
                "link", k + 1, "max deviation", float(maxdev), "frame", float(norm(U)), flush=True
            )
    if expected_crossings is not None:
        require(n + 1 == expected_crossings, f"crossing count {n + 1} != survey {expected_crossings}")
    state, centre, *jet = recover(U, Z)
    tau, q, S, b, s = landing((p + state).entries())
    tc, qc, *_ = landing((p + centre).entries())
    F = col([qc[i] - a for i, a in zip(ids, z)])
    last = inflate(fixed(S, tau, 10), b, s)
    # One further fixed-time step followed by exact implicit re-expansion.
    G = nonlinear(last, jet)
    jet = [last[0] * v if g is None else last[0] * v + g for v, g in zip(jet, G)]
    P = event_jet(q, jet)
    M = layers(P)[0]
    C = (M.mid() - I(4)).inv().mid()
    E = I(4) - C * (M - I(4))
    CF = C * F
    box = col([a - b for a, b in zip(X, z)])
    K = col(z) - CF + E * box
    rr = mag(K - col(z))
    print(
        "crossings",
        n + 1,
        "step min separation lower",
        float(sep),
        "maxdev",
        float(maxdev),
        "tail",
        float(tail),
        "T",
        t + tau,
    )
    print("CF", mag(CF), "defect norm", norm(E), "K/r", rr / r)
    require(
        norm(E) < 1 and rr < r and all(a.contains_interior(b) for a, b in zip(X, K.entries())),
        "Krawczyk",
    )
    # The Euler reversor on this section. Its image of K must lie in X.
    a, b, l, m = K.entries()
    require(all(x.contains_interior(y) for x, y in zip(X, [a, a - b, -l - m, m])), "symmetry")
    print("monodromy", M)
    sizes = [top(a.v[k].rad() for a in P for k in ls) for ls in ix[1:]]
    print("jet radii", sizes)
    data = dict(
        row=row,
        steps=len(steps),
        prec=ctx.prec,
        N=plan["N"],
        space=plan["space"],
        width=plan["width"],
        centre=[str(a.fmpq()) for a in z],
        X=list(map(exact_interval, X)),
        H=exact_interval(H),
        period=exact_interval(t + tau),
        crossings=events + [exact_interval(t + tau)],
        C=table(C),
        F=table(F),
        CF=table(CF),
        K=table(K),
        defect=table(E),
        norm_upper=str(norm(E).fmpq()),
        K_ratio_upper=str(up(rr / r).fmpq()),
        max_link=str(maxdev.fmpq()),
        min_distance_fixed_chain=str(sep.fmpq()),
        time_tail_max=str(tail.fmpq()),
        jet_radii=[str(z.fmpq()) for z in sizes],
        jet=[
            {"".join(map(str, m)): exact_interval(a.v[i]) for i, m in enumerate(R4.mons) if i}
            for a in P
        ],
        python=platform.python_version(),
        flint=flint.__version__,
        backend=flint.__FLINT_VERSION__,
    )
    Path(f"jet{row}.json").write_text(json.dumps(data, indent=1))
    return P


if __name__ == "__main__":
    run(*[int(sys.argv[1])], *sys.argv[2:])
