"""Enclosed Birkhoff normal-form data of a 6D analytic symplectic return map
(the 6-variable analogue of kam/normalform_arb.py for the 4D planar map).

Variables: 6 canonical pairs (a,c,Z | pa,pc,phi), omega = da^dpa + dc^dpc + dZ^dphi.
Jet: truncated degree <= 3 in 6 variables -> 1 + 6 + 21 + 56 = 84 monomials
(monomials stored as exponent 6-tuples).

Given the translated jet F(y) = P(x*) - x*(=0) + ... (degree <= 3, real arb
balls) with F(0)=0 and DF symplectic mod deg>=3:

  1. linear spectrum: the characteristic polynomial of the 6x6 symplectic L is
     palindromic; with s = lambda + 1/lambda it is the cubic
        s^3 + c1 s^2 + (c2 - 3) s + (c3 - 2 c1),  c1=-tr L, c2=(tr^2-tr L^2)/2,
        c3=-(tr^3 - 3 tr tr L^2 + 2 tr L^3)/6.
     Three real roots s_i in (-2,2)  <=>  3 elliptic pairs, alpha_i =
     arccos(s_i/2)/(2 pi) cycles per return.
  2. order <= 4 non-resonance: |k.alpha - m| > 0 for k in Z^3, 1<=|k|_1<=4.
  3. cubic Birkhoff normal form: 3x3 twist matrix D = d omega / d I, det D.
"""
from __future__ import annotations

from itertools import combinations_with_replacement, product as iproduct
from math import prod

from flint import arb, acb, arb_mat, acb_mat, fmpq

NV = 6


class Inconclusive(ArithmeticError):
    pass


def need(ok, msg):
    if not ok:
        raise Inconclusive(msg)


def _monos(d):
    out = []
    for idx in combinations_with_replacement(range(NV), d):
        out.append(tuple(idx.count(j) for j in range(NV)))
    return out


M = [ _monos(d) for d in range(4) ]
ALL = M[1] + M[2] + M[3]
ZERO = (0,) * NV
M1 = [tuple(1 if i == j else 0 for j in range(NV)) for i in range(NV)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(m, k):
    return tuple(x - int(j == k) for j, x in enumerate(m))


def omega(x, y):
    return sum(x[i] * y[i + 3] - x[i + 3] * y[i] for i in range(3))


def conjugate(v):
    return [z.conjugate() for z in v]


def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def clean(jet, sparse=False):
    need(len(jet) == NV, "six outputs required")
    F = []
    for row in jet:
        if isinstance(row, dict):
            keys = set(row)
        else:
            keys = set(row)
        need(keys <= set(ALL) | {ZERO}, "invalid monomial")
        need(sparse or all(m in row for m in ALL), "incomplete degree-three jet")
        need(all(isinstance(a, (arb, int, fmpq, str)) for a in row.values()),
             "use real balls or exact data")
        need(arb(row.get(ZERO, 0)).is_zero(), "use the translated jet without constant")
        r = {m: arb(row.get(m, 0)) for m in ALL}
        need(all(a.is_finite() for a in r.values()), "nonfinite jet")
        F.append(r)
    return F


def symplectic_check(F):
    deriv = [[[(sub(m, j), m[j] * r[m]) for m in ALL if m[j]] for j in range(NV)] for r in F]
    for u in range(NV):
        for v in range(u + 1, NV):
            c = {ZERO: arb(-int(v == u + 3))}
            pairs = [(i, i + 3, 1) for i in range(3)] + [(i + 3, i, -1) for i in range(3)]
            for i, j, sign in pairs:
                for a, x in deriv[i][u]:
                    for b, y in deriv[j][v]:
                        if sum(a) + sum(b) <= 2:
                            m = add(a, b)
                            c[m] = c.get(m, arb(0)) + sign * x * y
            need(all(x.is_finite() and x.contains(0) for x in c.values()),
                 f"symplectic residual excludes zero, columns {u},{v}")


def _npoly_eval(c, s):
    # c = [c0,c1,c2,c3] ascending powers
    return ((c[3] * s + c[2]) * s + c[1]) * s + c[0]


def _npoly_deriv(c, s):
    return (3 * c[3] * s + 2 * c[2]) * s + c[1]


def spectrum(L):
    A = arb_mat(L)
    tr1 = A.trace()
    A2 = A * A
    tr2 = A2.trace()
    A3 = A2 * A
    tr3 = A3.trace()
    c1 = -tr1
    c2 = (tr1 * tr1 - tr2) / 2
    c3 = -(tr1 * tr1 * tr1 - 3 * tr1 * tr2 + 2 * tr3) / 6
    # cubic in s: s^3 + c1 s^2 + (c2-3) s + (c3 - 2 c1)
    cc = [c3 - 2 * c1, c2 - 3, c1, arb(1)]
    # initial guesses from double precision
    import numpy as np
    cf = [float(x.mid()) for x in cc]
    roots_f = np.roots(list(reversed(cf)))
    s = []
    for r in roots_f:
        if abs(r.imag) > 1e-8:
            raise Inconclusive("complex root of the s-cubic")
        x = arb(float(r.real))
        for _ in range(40):
            px = _npoly_eval(cc, x)
            dx = _npoly_deriv(cc, x)
            if dx.contains(0):
                raise Inconclusive("zero derivative")
            xn = x - px / dx
            if xn.contains(x) or xn == x:
                x = xn
                break
            x = xn
        need(x.is_finite(), "root not finite")
        # verify: p(x) contains 0 and p'(x) excludes 0 -> a unique simple root sits in x
        need(_npoly_eval(cc, x).contains(0), "root enclosure fails")
        need(not _npoly_deriv(cc, x).contains(0), "derivative contains zero")
        s.append(x)
    s.sort(key=lambda z: z.mid())
    for i in range(3):
        need(s[i].lower() > -2 and s[i].upper() < 2, "root outside (-2,2): not elliptic")
        if i:
            need(s[i - 1].upper() < s[i].lower(), "roots not separated")
    alpha = [(z / 2).acos() / (2 * arb.pi()) for z in s]
    lam = [acb(z / 2, (4 - z * z).sqrt() / 2) for z in reversed(s)]
    return dict(c1=c1, c2=c2, c3=c3, cubic=[arb(1), c1, c2 - 3, c3 - 2 * c1],
                s=s, alpha=alpha, trace_lambda=lam)


def eigen_basis(L, spec):
    A = acb_mat(L)
    roots, R = A.eig(right=True, algorithm="rump")
    need(len(roots) == NV and all(z.is_finite() for z in roots), "isolation")
    lam = spec["trace_lambda"]
    match = []
    for z in lam + conjugate(lam):
        choices = [i for i, t in enumerate(roots) if t.overlaps(z)]
        need(len(choices) == 1, "ambiguous trace/Rump match")
        match.append(choices[0])
    need(len(set(match)) == NV, "not a bijection")
    v = []
    sig = []
    for i in match[:3]:
        w = [R[j, i] for j in range(NV)]
        W = omega(w, conjugate(w))
        need(W.is_finite() and W.real.contains(0) and (W.imag > 0 or W.imag < 0), "Krein sign")
        sig.append(1 if W.imag > 0 else -1)
        v.append([z / abs(W.imag).sqrt() for z in w])
    cols = v + [conjugate(w) for w in v]
    B = acb_mat([list(r) for r in zip(*cols)])
    Bi = B.inv()
    need(all(z.is_finite() for z in Bi.entries()), "basis singular")
    return lam, B, Bi, sig, roots


def product(mu, m):
    return prod((z for z, n in zip(mu, m) for _ in range(n)), start=acb(1))


def nonres(lam, alpha):
    g = []
    angles = []
    ks = [k for k in iproduct(range(-4, 5), repeat=3)
          if 1 <= abs(k[0]) + abs(k[1]) + abs(k[2]) <= 4]
    for k in ks:
        mu = lam + conjugate(lam)
        exps = tuple(max(k[i], 0) for i in range(3)) + tuple(max(-k[i], 0) for i in range(3))
        p = product(mu, exps)
        g.append(((p - 1).abs_lower(), k))
        v = sum(k[i] * alpha[i] for i in range(3))
        angles.append((min((v - n).abs_lower() for n in range(-4, 5)), k))
    need(len(g) == 128 and all(t > 0 for t, k in g + angles),
         "order-four resonance or wide input")
    return min(g), min(angles)


def linear_substitution(B):
    S = {ZERO: {ZERO: acb(1)}}
    for m in ALL:
        j = next(i for i, n in enumerate(m) if n)
        z = {}
        for k in range(NV):
            for p, v in S[sub(m, j)].items():
                t = add(p, M1[k])
                z[t] = z.get(t, acb(0)) + v * B[j, k]
        S[m] = z
    return S


def _widen(x, terms):
    er = sum((z.real.abs_upper() * r for z, r in terms), arb(0)).upper()
    ei = sum((z.imag.abs_upper() * r for z, r in terms), arb(0)).upper()
    return x + acb(arb(0, er), arb(0, ei))


def uniform_radius(D0, S):
    def passes(r):
        W = [[D0[i][j] + arb(0, (S[i][j] * r).upper()) for j in range(3)] for i in range(3)]
        d = det3(W)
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
    F = clean(jet, sparse)
    symplectic_check(F)
    L = [[r[m] for m in M[1]] for r in F]
    spec = spectrum(L)
    lam, B, Bi, sig, roots = eigen_basis(L, spec)
    mu = lam + conjugate(lam)
    nr, ang = nonres(lam, spec["alpha"])
    S = linear_substitution(B)
    G = [{} for _ in range(NV)]
    G0 = [{} for _ in range(NV)]
    weights = [{} for _ in range(NV)]
    for i in range(NV):
        for p in ALL:
            a = acb(0)
            terms = []
            for j in range(NV):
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
    lin = [G[i][m] - (mu[i] if i == j else 0) for i in range(NV) for j, m in enumerate(M[1])]
    need(all(z.is_finite() and z.contains(0) for z in lin), "diagonalization")
    P = [{} for _ in range(NV)]
    div = []
    for i in range(NV):
        for m in M[2]:
            den = product(mu, m) - mu[i]
            need(den.is_finite() and den.abs_lower() > 0, "quadratic divisor")
            div.append(den.abs_lower())
            P[i][m] = G[i][m] / den
    # F o (Id+P) = (Id+P) o (Lambda+H3) mod degree 4 :  H3 = G3 + DG2(u) P(u)
    H = [dict((m, G0[i][m]) for m in M[3]) for i in range(NV)]
    for i in range(NV):
        for m in M[2]:
            for j, n in enumerate(m):
                if n:
                    for p, v in P[j].items():
                        H[i][add(sub(m, j), p)] += n * G[i][m] * v
    new = [{m: _widen(H[i][m], weights[i][m]) for m in M[3]} for i in range(NV)]
    # resonant cubic monomials u_i u_j conj(u_j) : exponent e_i + e_j + e_{3+j}
    e = lambda i: tuple(1 if k == i else 0 for k in range(NV))
    c = [[new[i][add(e(i), add(e(j), e(3 + j)))] for j in range(3)] for i in range(3)]
    d = [[acb(0)] * 3 for _ in range(3)]
    D0 = [[arb(0)] * 3 for _ in range(3)]
    sens = [[arb(0)] * 3 for _ in range(3)]
    for i in range(3):
        factor = acb(0, -1) * lam[i].conjugate() / (2 * arb.pi())
        for j in range(3):
            m = add(e(i), add(e(j), e(3 + j)))
            q = H[i][m] * factor
            terms = [(w * factor, r) for w, r in weights[i][m]]
            d[i][j] = _widen(q, terms)
            need(d[i][j].is_finite() and d[i][j].imag.contains(0), "nonreal twist")
            D0[i][j] = sig[i] * q.real
            sens[i][j] = sum((w.real.abs_upper() for w, r in terms), arb(0)).upper()
    D = [[sig[i] * d[i][j].real for j in range(3)] for i in range(3)]
    gaps = [D[i][j] - D[j][i] for i in range(3) for j in range(i + 1, 3)]
    need(all(g.contains(0) for g in gaps), "off-diagonals inconsistent")
    detD = det3(D)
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
        "symmetry_gap": gaps,
        "twist_ok": ok,
        "D_at_cubic_mid": D0,
        "cubic_sensitivity": sens,
        "uniform_cubic_radius": uniform_radius(D0, sens),
    }
    if verbose:
        for k in ("s", "alpha", "sigma", "nonres", "nonres_alpha", "divisor_min",
                  "D", "detD", "symmetry_gap", "cubic_sensitivity",
                  "uniform_cubic_radius"):
            print(k, ans[k])
    if require_twist:
        need(ok, "determinant includes zero")
    return ans
