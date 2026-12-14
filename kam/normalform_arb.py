"""Enclosed Birkhoff coefficients of a 4D analytic symplectic return map.
Real Taylor coefficients, no factorials beyond Taylor normalization.
Prerequisite: input boxes contain the complete jet at the true fixed point
and the exact map is symplectic. Consistency checks cannot establish that.
"""

import json
from itertools import combinations_with_replacement
from math import prod
from flint import arb, acb, arb_mat, acb_mat, fmpq


class Inconclusive(ArithmeticError):
    pass


def need(ok, msg):
    if not ok:
        raise Inconclusive(msg)


def mono(idx):
    return tuple(idx.count(j) for j in range(4))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(m, k):
    return tuple(x - int(j == k) for j, x in enumerate(m))


def table(f, n=2):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def det(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def omega(x, y):
    return x[0] * y[2] - x[2] * y[0] + x[1] * y[3] - x[3] * y[1]


def conjugate(v):
    return [z.conjugate() for z in v]


M = [[mono(t) for t in combinations_with_replacement(range(4), d)] for d in range(4)]
ALL = M[1] + M[2] + M[3]


def clean(jet, sparse):
    need(len(jet) == 4, "four outputs required")
    F = []
    for row in jet:
        need(set(row) <= set(ALL + M[0]), "invalid monomial")
        need(sparse or all(m in row for m in ALL), "incomplete degree-three jet")
        need(
            all(isinstance(a, (arb, int, fmpq, str)) for a in row.values()),
            "use real balls or exact data",
        )
        need(arb(row.get(M[0][0], 0)).is_zero(), "use the translated jet without constant")
        r = {m: arb(row.get(m, 0)) for m in ALL}
        need(all(a.is_finite() for a in r.values()), "nonfinite jet")
        F.append(r)
    return F


def symplectic_check(F):
    # DF^t J DF = J modulo terms of degree >=3.
    deriv = [[[(sub(m, j), m[j] * r[m]) for m in ALL if m[j]] for j in range(4)] for r in F]
    for u in range(4):
        for v in range(u + 1, 4):
            c = {M[0][0]: arb(-int(v == u + 2))}
            for i, j, sign in [(0, 2, 1), (1, 3, 1), (2, 0, -1), (3, 1, -1)]:
                for a, x in deriv[i][u]:
                    for b, y in deriv[j][v]:
                        if sum(a) + sum(b) <= 2:
                            m = add(a, b)
                            c[m] = c.get(m, arb(0)) + sign * x * y
            need(
                all(x.is_finite() and x.contains(0) for x in c.values()),
                f"symplectic residual excludes zero, columns {u},{v}",
            )


def spectrum(L):
    A = arb_mat(L)
    a = A.trace()
    b = (a * a - (A * A).trace()) / 2
    disc = a * a - 4 * (b - 2)
    need(disc > 0, "discriminant")
    s = [(a - disc.sqrt()) / 2, (a + disc.sqrt()) / 2]
    need(s[0] > -2 and s[0] < s[1] and s[1] < 2, "simple ellipticity")
    alpha = [(z / 2).acos() / (2 * arb.pi()) for z in s]
    lam = [acb(z / 2, (4 - z * z).sqrt() / 2) for z in reversed(s)]
    return dict(a=a, b=b, disc=disc, s=s, alpha=alpha, trace_lambda=lam)


def eigen_basis(L, spec):
    A = acb_mat(L)
    roots, R = A.eig(right=True, algorithm="rump")
    need(len(roots) == 4 and all(z.is_finite() for z in roots), "isolation")
    lam = spec["trace_lambda"]
    match = []
    for z in lam + conjugate(lam):
        choices = [i for i, t in enumerate(roots) if t.overlaps(z)]
        need(len(choices) == 1, "ambiguous trace/Rump match")
        match.append(choices[0])
    need(len(set(match)) == 4, "not a bijection")
    v = []
    sig = []
    for i in match[:2]:
        w = [R[j, i] for j in range(4)]
        W = omega(w, conjugate(w))
        need(W.is_finite() and W.real.contains(0) and (W.imag > 0 or W.imag < 0), "Krein sign")
        sig.append(1 if W.imag > 0 else -1)
        v.append([z / abs(W.imag).sqrt() for z in w])
    cols = v + [conjugate(w) for w in v]
    B = acb_mat([list(r) for r in zip(*cols)])
    # Generic interval inverse also tests invertibility.
    Bi = B.inv()
    need(all(z.is_finite() for z in Bi.entries()), "basis singular")
    return lam, B, Bi, sig, roots


def product(mu, m):
    # Integer powers by repeated multiplication, no branch of log.
    return prod((z for z, n in zip(mu, m) for _ in range(n)), start=acb(1))


def nonres(lam, alpha):
    g = []
    angles = []
    for k in range(-4, 5):
        for l in range(-4, 5):
            if not 1 <= abs(k) + abs(l) <= 4:
                continue
            mu = lam + conjugate(lam)
            p = product(mu, (max(k, 0), max(l, 0), max(-k, 0), max(-l, 0)))
            g.append(((p - 1).abs_lower(), (k, l)))
            v = k * alpha[0] + l * alpha[1]
            angles.append((min((v - n).abs_lower() for n in range(-2, 3)), (k, l)))
    need(len(g) == 40 and all(t > 0 for t, k in g + angles), "order-four resonance or wide input")
    return min(g), min(angles)


def linear_substitution(B):
    # S[m][p] is [u^p] (Bu)^m.
    S = {M[0][0]: {M[0][0]: acb(1)}}
    for m in ALL:
        j = next(i for i, n in enumerate(m) if n)
        z = {}
        for k in range(4):
            for p, v in S[sub(m, j)].items():
                t = add(p, M[1][k])
                z[t] = z.get(t, acb(0)) + v * B[j, k]
        S[m] = z
    return S


def _widen(x, terms):
    er = sum((z.real.abs_upper() * r for z, r in terms), arb(0)).upper()
    ei = sum((z.imag.abs_upper() * r for z, r in terms), arb(0)).upper()
    return x + acb(arb(0, er), arb(0, ei))


def uniform_radius(D0, S):
    """Sufficient common input radius at these midpoints and lower-degree boxes.
    A verified dyadic trial, not a necessary threshold."""

    def passes(r):
        W = table(lambda i, j: D0[i][j] + arb(0, (S[i][j] * r).upper()))
        d = det(W)
        return d.is_finite() and not d.contains(0)

    if not passes(arb(0)):
        return arb(0)
    lo, hi = arb(0), arb(1)
    for _ in range(64):
        if not passes(hi):
            break
        lo, hi = hi, hi * 2
    for _ in range(100):
        m = ((lo + hi) / 2).mid()
        if passes(m):
            lo = m
        else:
            hi = m
    return lo


def torsion(jet, verbose=False, *, sparse=False, require_twist=True):
    """Same main keys as normalform.torsion. Missing terms fail by default.
    sparse=True is an explicit assertion that every missing coefficient is zero.
    require_twist=False permits an inconclusive determinant for diagnosis."""
    F = clean(jet, sparse)
    symplectic_check(F)
    L = [[r[m] for m in M[1]] for r in F]
    spec = spectrum(L)
    lam, B, Bi, sig, roots = eigen_basis(L, spec)
    mu = lam + conjugate(lam)
    nr, ang = nonres(lam, spec["alpha"])
    S = linear_substitution(B)
    G = [{} for _ in range(4)]
    G0 = [{} for _ in range(4)]
    weights = [{} for _ in range(4)]
    for i in range(4):
        for p in ALL:
            a = acb(0)
            terms = []
            for j in range(4):
                for m in M[sum(p)]:
                    w = Bi[i, j] * S[m][p]
                    x = F[j][m]
                    if sum(p) == 3:
                        terms.append((w, x.rad()))
                        x = x.mid()
                    a += w * x
            G0[i][p] = a
            G[i][p] = _widen(a, terms) if terms else a
            if terms:
                weights[i][p] = terms
    lin = [G[i][m] - (mu[i] if i == j else 0) for i in range(4) for j, m in enumerate(M[1])]
    need(all(z.is_finite() and z.contains(0) for z in lin), "diagonalization")
    P = [{} for _ in range(4)]
    div = []
    for i in range(4):
        for m in M[2]:
            den = product(mu, m) - mu[i]
            need(den.is_finite() and den.abs_lower() > 0, "quadratic divisor")
            div.append(den.abs_lower())
            P[i][m] = G[i][m] / den
    # F o (Id+P) = (Id+P) o (Lambda+H3) mod degree 4.
    # Hence H3=G3+DG2(u)P(u), with no extra DP term.
    H = [dict((m, G0[i][m]) for m in M[3]) for i in range(4)]
    for i in range(4):
        for m in M[2]:
            for j, n in enumerate(m):
                if n:
                    for p, v in P[j].items():
                        H[i][add(sub(m, j), p)] += n * G[i][m] * v
    new = [{m: _widen(H[i][m], weights[i][m]) for m in M[3]} for i in range(4)]
    c = table(lambda i, j: new[i][mono([i, j, 2 + j])])
    d = table(lambda i, j: acb(0))
    D0 = table(lambda i, j: arb(0))
    sens = table(lambda i, j: arb(0))
    for i in range(2):
        factor = acb(0, -1) * lam[i].conjugate() / (2 * arb.pi())
        for j in range(2):
            m = mono([i, j, 2 + j])
            q = H[i][m] * factor
            terms = [(w * factor, r) for w, r in weights[i][m]]
            d[i][j] = _widen(q, terms)
            need(d[i][j].is_finite() and d[i][j].imag.contains(0), "nonreal twist")
            D0[i][j] = sig[i] * q.real
            sens[i][j] = sum((w.real.abs_upper() for w, r in terms), arb(0)).upper()
    D = table(lambda i, j: sig[i] * d[i][j].real)
    gap = D[0][1] - D[1][0]
    need(gap.contains(0), "off-diagonals inconsistent")
    detD = det(D)
    ok = detD.is_finite() and not detD.contains(0)
    ans = {
        **spec,
        "lambda": lam,
        "sigma": sig,
        "mu": mu,
        "B": B,
        "rump": roots,
        "lin_dev": max(z.abs_upper() for z in lin),
        "divisor_min": min(div),
        "divisors": div,
        "nonres": nr,
        "nonres_alpha": ang,
        "c": c,
        "d": d,
        "D": D,
        "detD": detD,
        "G": G,
        "New3": new,
        "symmetry_gap": gap,
        "twist_ok": ok,
        "D_at_cubic_mid": D0,
        "cubic_sensitivity": sens,
        "uniform_cubic_radius": uniform_radius(D0, sens),
    }
    if verbose:
        for k in (
            "s",
            "alpha",
            "sigma",
            "nonres",
            "nonres_alpha",
            "divisor_min",
            "d",
            "D",
            "detD",
            "symmetry_gap",
            "cubic_sensitivity",
            "uniform_cubic_radius",
        ):
            print(k, ans[k])
    if require_twist:
        need(ok, "determinant includes zero")
    return ans


def read_jet(path):
    """Only read complete, real coefficient endpoint pairs, never old stripped J."""

    def interval(q):
        a, b = map(fmpq, q)
        need(a <= b, "reversed bounds")
        return arb(a).union(arb(b))

    rows = json.loads(open(path).read())["jet"]
    return [{tuple(map(int, m)): interval(q) for m, q in r.items()} for r in rows]
