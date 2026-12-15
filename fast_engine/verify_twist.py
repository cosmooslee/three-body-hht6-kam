#!/usr/bin/env python3
"""Independent verification of the cubic Birkhoff twist of HHT rows 1 and 6.

Run "python verify_twist.py" in HHT6. Optional positional rows: 1 and/or 6.
Requires python-flint 0.9.0 and the standard library. Writes rational interval
endpoints to twist_independent{row}.json. Exit 0 requires every check to pass.

Scope. The sole mathematical input is the translated real jet through degree
three. Row 1 additionally uses the period in jet1.json for the scale test.
This does NOT verify jet provenance, the return-map computation itself,
the orbit, the ODE integration, or the KAM criterion. It assumes the boxes
contain the jet of a genuinely symplectic map at its fixed point. Algebraic
consistency tests cannot prove that assumption. The delivered torsion files
are read only after the independent computation, to compare conclusions.

Method. Isolate real trace roots by interval signs. Obtain real invariant
planes by the spectral projections of L+L^sharp. Normalize a Darboux basis.
Factor off the signed rotations. Take the formal logarithm of the remaining
near-identity map. Use a real scalar Hamiltonian Lie transform and average
the resulting quartic Hamiltonian over the two oscillator angles. As a second
readout, project the drift of each real mode independently on 8-point angular
grids. No eigensolver, complex normal form or producer imports are used.
"""

import argparse
import hashlib
import json
import platform
import sys
import time
from itertools import combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path

import flint
from flint import arb, acb, arb_mat, fmpq, ctx

PREC = 256
AXES = range(4)
MODES = range(2)
PAIRS = list(combinations_with_replacement(AXES, 2))
TRIPLES = list(combinations_with_replacement(AXES, 3))
QUARTETS = list(combinations_with_replacement(AXES, 4))
SLOTS = {r: sorted(set(permutations(r))) for r in PAIRS + TRIPLES + QUARTETS}
KEYS = {"".join(str(t.count(i)) for i in AXES): t for t in [(i,) for i in AXES] + PAIRS + TRIPLES}
LIMITS = (
    ("-37.610", "-37.609"),
    ("3.510", "3.511"),
    ("3.510", "3.511"),
    ("0.081", "0.082"),
    ("-15.373", "-15.372"),
)
SCOPE = (
    "Twist conditional on a valid symplectic fixed-point jet. Does not verify "
    "jet provenance, the return-map computation itself, or the KAM criterion."
)


class Failure(Exception):
    pass


def must(ok, message):
    if not ok:
        raise Failure(message)


def rows(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def eye(n):
    return arb_mat(rows(n, lambda i, j: int(i == j)))


def form():
    return arb_mat([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])


def max_abs(seq):
    a = list(seq)
    must(a and all(z.is_finite() for z in a), "empty or nonfinite bound")
    return max(z.abs_lower() for z in a).union(max(z.abs_upper() for z in a))


def minimum(seq):
    a = list(seq)
    must(a and all(z.is_finite() for z in a), "empty or nonfinite minimum")
    return min(z.lower() for z in a).union(min(z.upper() for z in a))


def zero_test(seq):
    return all(z.is_finite() and z.contains(0) for z in seq)


def encode(x):
    if isinstance(x, arb):
        must(x.is_finite(), "nonfinite report entry")
        return [str(x.lower().fmpq()), str(x.upper().fmpq())]
    if isinstance(x, acb):
        return {"re": encode(x.real), "im": encode(x.imag)}
    if isinstance(x, arb_mat):
        return encode(x.tolist())
    if isinstance(x, dict):
        return {k: encode(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [encode(v) for v in x]
    return x


def endpoints(pair):
    must(
        isinstance(pair, (tuple, list))
        and len(pair) == 2
        and all(isinstance(v, str) for v in pair),
        "expected rational endpoint strings",
    )
    a, b = [fmpq(v) for v in pair]
    must(a <= b, "reversed rational endpoints")
    return arb(a), arb(b)


def enclose(pair):
    a, b = endpoints(pair)
    return a.union(b)


def covers(x, pair):
    a, b = endpoints(pair)
    return x.contains(a) and x.contains(b)


def overlaps(x, pair):
    a, b = endpoints(pair)
    # Compare to the actual endpoint balls, not a widened union of them.
    return bool(x.upper() >= a and x.lower() <= b)


def fmt(x):
    if isinstance(x, arb):
        return x.str(17, more=True)
    if isinstance(x, (tuple, list)):
        return "  ".join(fmt(v) for v in x)
    return str(x)


def unique_keys(pairs):
    result = {}
    for k, v in pairs:
        must(k not in result, f"duplicate JSON key {k}")
        result[k] = v
    return result


class Checks:
    def __init__(self):
        self.results = []

    def test(self, name, ok, value):
        self.results.append({"name": name, "pass": bool(ok), "value": value})

    def require(self, name, ok, value):
        self.test(name, ok, value)
        must(ok, name)

    def show(self, row):
        print(
            f"\nHHT row {row}     |     {PREC} bits     |     endpoints in twist_independent{row}.json"
        )
        print(f"{'Result':<7} {'Check':<41} Values (Arb balls)")
        for r in self.results:
            s = "PASS" if r["pass"] else "FAIL"
            print(f"{s:<7} {r['name']:<41} {fmt(r['value'])}")


def read_input(raw, n):
    obj = json.loads(raw, object_pairs_hook=unique_keys)
    must(obj["row"] == n, "wrong jet row")
    data = obj["jet"]
    must(
        len(data) == 4 and all(set(d) == set(KEYS) for d in data),
        "need exactly four outputs with 34 different monomials each",
    )
    F = [{KEYS[k]: enclose(x) for k, x in d.items()} for d in data]
    L = arb_mat([[p[i,] for i in AXES] for p in F])

    # Convert ordinary monomial coefficients to symmetric multilinear entries.
    def tensor(slots):
        return {t: [p[t] / len(SLOTS[t]) for p in F] for t in slots}

    return L, tensor(PAIRS), tensor(TRIPLES), enclose(obj["period"]) if n == 1 else None


def isolate(a, b, side):
    # p = s^2 - a*s + b-2. Every member of the interval family has the
    # indicated endpoint signs. One simple root in each disjoint bracket.
    def p(x):
        return (x - a) * x + b - 2

    split = (a / 2).mid()
    lo, hi = (arb(-2), split) if side < 0 else (split, arb(2))
    must(-2 < split < 2 and side * p(lo) < 0 and side * p(hi) > 0, "root bracket")
    cell = arb(1) / (1 << 64)
    for _ in range(90):
        if hi - lo <= cell:
            break
        m = ((lo + hi) / 2).mid()
        sign = side * p(m)
        if sign > 0:
            hi = m
        elif sign < 0:
            lo = m
        else:
            break
    # Predeclared 64-bit isolation grid with one guard cell at both ends.
    # The expanded bracket itself must still have strict signs.
    lo = (lo - cell).lower()
    hi = (hi + cell).upper()
    left, right = p(lo), p(hi)
    must(side * left < 0 and side * right > 0, "lost isolating signs")
    return lo.union(hi), {"bracket": [lo, hi], "polynomial_values": [left, right]}


def spectrum(L, checks, res):
    J = form()
    defect = L.transpose() * J * L - J
    checks.require(
        "L^T J L - J contains 0, max abs", zero_test(defect.entries()), max_abs(defect.entries())
    )
    a = L.trace()
    b = (a * a - (L * L).trace()) / 2
    disc = a * a - 4 * (b - 2)
    cp = list(L.charpoly().coeffs())
    pal = [cp[i] - z for i, z in enumerate([1, -a, b, -a, 1])]
    checks.require("a, b, reciprocal polynomial", len(cp) == 5 and zero_test(pal), [a, b])
    checks.require("discriminant > 0", disc > 0, disc)
    iso = [isolate(a, b, k) for k in [-1, 1]]
    s = [t[0] for t in iso]
    checks.require("-2 < s1 < s2 < 2", s[0] > -2 and s[0] < s[1] and s[1] < 2, s)
    alpha = [(v / 2).acos() / (2 * arb.pi()) for v in s]
    checks.require("alpha (trace order)", all(0 < z < arb(1) / 2 for z in alpha), alpha)
    res.update(
        L=L,
        symplectic_residual=defect,
        a=a,
        b=b,
        disc=disc,
        characteristic_ascending=cp,
        roots=[r[1] for r in iso],
        s=s,
        alpha=alpha,
    )
    return s, alpha


def planes(L, s, checks, res):
    J = form()
    sharp = -J * L.transpose() * J
    A = L + sharp
    basis = arb_mat(4, 4)
    R = arb_mat(4, 4)
    diagnostics = []
    signs = []
    lambdas = []
    # Plane order has decreasing real part to match the twist convention.
    for j, t in enumerate((1, 0)):
        P = (A - eye(4) * s[1 - t]) / (s[t] - s[1 - t])
        c = s[t] / 2
        d = (1 - c * c).sqrt()
        must(d > 0, "vanishing sine")
        candidates = []
        for k in AXES:
            u = arb_mat([[P[i, k]] for i in AXES])
            w = (L * u - u * c) / d
            area = (u.transpose() * J * w)[0, 0]
            candidates.append((area.abs_lower(), u, w, area, k))
        # Largest certified area, not a floating pivot.
        _, u, w, area, k = max(candidates, key=lambda z: z[0])
        must(area > 0 or area < 0, "unresolved Krein sign")
        scale = abs(area).sqrt()
        v = [acb(u[i, 0], -w[i, 0]) / (2 * abs(area)).sqrt() for i in AXES]
        pairing = sum(
            (v[i] * J[i, l] * v[l].conjugate() for i, l in product(AXES, repeat=2)), acb(0)
        )
        must(pairing.real.contains(0) and (pairing.imag > 0 or pairing.imag < 0), "Krein pairing")
        sign = 1 if pairing.imag > 0 else -1
        lm = acb(c, d)
        ev_res = [sum((L[i, l] * v[l] for l in AXES), acb(0)) - lm * v[i] for i in AXES]
        must(
            zero_test(ev_res) and pairing.imag.contains(sign) and sign * area > 0,
            "eigenvector normalization or residual",
        )
        signs.append(sign)
        lambdas.append(lm)
        for i in AXES:
            basis[i, j] = u[i, 0] / scale
            basis[i, j + 2] = sign * w[i, 0] / scale
        R[j, j] = R[j + 2, j + 2] = c
        R[j + 2, j] = sign * d
        R[j, j + 2] = -sign * d
        diagnostics.append(
            dict(
                projector=P,
                column=k,
                oriented_area=area,
                lambda_upper=lm,
                eigenvector=v,
                omega=pairing,
                residual=ev_res,
            )
        )
    vol = basis.det()
    checks.require("Darboux frame det > 0, contains 1", vol > 0 and vol.contains(1), vol)
    orth = basis.transpose() * J * basis - J
    conj = L * basis - basis * R
    checks.require(
        "Krein signs and Darboux frame",
        zero_test(orth.entries()) and zero_test(conj.entries()),
        [signs, max_abs(orth.entries()), max_abs(conj.entries())],
    )
    res.update(
        sigma=signs,
        modes=diagnostics,
        real_frame=basis,
        frame_det=vol,
        rotation=R,
        frame_symplectic_residual=orth,
        rotation_residual=conj,
    )
    return basis, R, lambdas


def divisors(alpha, lambdas, checks, res):
    angles = []
    circle = []
    for k, l in product(range(-4, 5), repeat=2):
        if 1 <= abs(k) + abs(l) <= 4:
            value = k * alpha[0] + l * alpha[1]
            gaps = [abs(value - m) for m in range(-2, 3)]
            angles.append(
                dict(k=[k, l], value=value, gaps_n_minus2_to_2=gaps, distance=minimum(gaps))
            )
            z = acb(1)
            for lm, m in zip(reversed(lambdas), (k, l)):
                for _ in range(abs(m)):
                    z *= lm if m > 0 else lm.conjugate()
            circle.append(dict(k=[k, l], gap=abs(z - 1)))
    ag = minimum(t["distance"] for t in angles)
    cg = minimum(t["gap"] for t in circle)
    checks.require("40 k x 5 n, minimum distance", len(angles) == 40 and ag > 0, ag)
    checks.require("40 unit-circle gaps, minimum", len(circle) == 40 and cg > 0, cg)
    mu = lambdas + [z.conjugate() for z in lambdas]
    div = []
    for j in AXES:
        for u, v in PAIRS:
            z = mu[u] * mu[v] - mu[j]
            div.append(
                dict(
                    output=j, exponents=[(u, v).count(k) for k in AXES], divisor=z, modulus=abs(z)
                )
            )
    dg = minimum(t["modulus"] for t in div)
    checks.require("40 quadratic divisors, min abs", len(div) == 40 and dg > 0, dg)
    res.update(
        angle_gaps=angles,
        angle_min=ag,
        multiplier_gaps=circle,
        multiplier_min=cg,
        mu=mu,
        quadratic_divisors=div,
        divisor_min=dg,
    )


def pullback(Z, slots):
    # Entries represent symmetric forms, NOT monomial coefficients.
    # The (i,j) entry contracts all permutations of input indices j with
    # columns of Z indexed by i. E.g. S[Zx,Zx,Zx] = (P*S)[x,x,x].
    return arb_mat(
        [
            [sum((prod(Z[k, l] for k, l in zip(p, i)) for p in SLOTS[j]), arb(0)) for j in slots]
            for i in slots
        ]
    )


def transform(T, Z, left, slots):
    old = arb_mat([T[m] for m in slots]).transpose()
    new = left * old * pullback(Z, slots).transpose()
    return {m: [new[i, k] for i in AXES] for k, m in enumerate(slots)}


def key(*indices):
    return tuple(sorted(indices))


def dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), arb(0))


def J_times(x):
    return [x[2], x[3], -x[0], -x[1]]


def minus_J_times(x):
    return [-x[2], -x[3], x[0], x[1]]


def bilinear(T, x, y):
    return [
        sum(
            (
                vec[i] * (x[k] * y[l] if k == l else x[k] * y[l] + x[l] * y[k])
                for (k, l), vec in T.items()
            ),
            arb(0),
        )
        for i in AXES
    ]


def cubic(T, x):
    weights = {t: len(SLOTS[t]) * prod(x[k] for k in t) for t in TRIPLES}
    return [sum((T[t][i] * weights[t] for t in TRIPLES), arb(0)) for i in AXES]


def cubic_log(A, B):
    # R^-1 F(x) = x + A[x,x] + B[x,x,x].
    # Exp(X+Y) = id + X + Y + (DX)X/2, where X=A[x,x].
    out = {}
    for t in TRIPLES:
        values = []
        for i in AXES:
            square = arb(0)
            for p in range(3):
                k = t[p]
                remainder = t[:p] + t[p + 1 :]
                square += sum((A[key(k, l)][i] * A[remainder][l] for l in AXES), arb(0))
            values.append(B[t][i] - square / 3)
        out[t] = values
    return out


def integrate_vector(T, slots, checks):
    # Positive rotations use X_H = -J grad H, hence grad H = J X_H.
    # Full tensor symmetry is necessary for a scalar potential.
    d = len(slots[0])
    G = {t: J_times(y) for t, y in T.items()}
    H = {}
    residual = []
    for t in slots:
        partials = [G[t[:p] + t[p + 1 :]][t[p]] for p in range(d)]
        residual.extend(x - y for i, x in enumerate(partials) for y in partials[:i])
        # Euler homogeneity, retaining all input dependencies as intervals.
        H[t] = sum(partials, arb(0)) / (d * d)
    checks.require(
        f"log degree {d - 1} Hamiltonian, max defect", zero_test(residual), max_abs(residual)
    )
    return H, max_abs(residual)


def lie_generator(H3, R, checks, res):
    # For C = time-one flow of the cubic S, C^-1 F C = R times
    # exp(-X_{S o R}) exp(X_{H3}+X_{H4}) exp(X_S) to the required order.
    # Solve one real 20-by-20 symmetric-tensor system, without complex divisors.
    M = pullback(R, TRIPLES) - eye(len(TRIPLES))
    h = arb_mat([[H3[t]] for t in TRIPLES])
    # Use an arbitrary dyadic preconditioner and prove it works by a real
    # contraction. The inverse of the midpoint is not trusted as exact.
    C = M.mid().inv().mid()
    error = eye(len(TRIPLES)) - C * M
    q = max(
        sum((error[i, k].abs_upper() for k in range(len(TRIPLES))), arb(0)).upper()
        for i in range(len(TRIPLES))
    )
    must(q.is_finite() and q < 1, "singular real cubic homological system")
    point = (C * h).mid()
    correction = C * (h - M * point)
    bound = max(z.abs_upper() for z in correction.entries()) / (1 - q)
    # The residual equation for S-point is correction + error*(S-point).
    delta = arb_mat([[arb(0, bound.upper())] for _ in TRIPLES])
    sol = point + correction + error * delta
    residual = (M * sol - h).entries()
    checks.require("real cubic Lie solve, norm bound", zero_test(residual) and q < 1, q)
    coeff = {t: sol[i, 0] for i, t in enumerate(TRIPLES)}
    field = {m: minus_J_times([3 * coeff[key(i, *m)] for i in AXES]) for m in PAIRS}
    res["homological_solve"] = {
        "dimension": len(TRIPLES),
        "contraction_norm_upper": q,
        "error_bound": bound,
        "residual": residual,
        "generator_tensor": {"".join(map(str, k)): v for k, v in coeff.items()},
    }
    return field


def action_hessian(A, H4, W):
    # The quartic Lie Hamiltonian after removing H3 is
    # K4 = H4 + (grad H3 . X_S)/2. Angular averages of q^4,p^4,
    # q^2 p^2 equal 3I^2/2, 3I^2/2, I^2/2 for I=(q^2+p^2)/2.
    # Mixed second moments in distinct planes multiply. Odd moments vanish.
    average = [arb(0), arb(0), arb(0)]  # I0^2, I0 I1, I1^2
    for t in QUARTETS:
        if any(t.count(j) % 2 for j in AXES):
            continue
        idx = sum(i % 2 for i in t) // 2
        weight = arb(1) if idx == 1 else arb(3 if t[0] == t[-1] else 1) / 2
        component = arb(0)
        for a, b, c, d in SLOTS[t]:
            component += H4[t] + dot(J_times(A[key(a, b)]), W[key(c, d)]) / 2
        average[idx] += weight * component
    x, y, z = average
    scale = 2 * arb.pi()
    return average, [[2 * x / scale, y / scale], [y / scale, 2 * z / scale]]


def phase_drift(A, Y, W):
    # Independent row-by-row readout in real planes. A grid of eight roots
    # integrates all Fourier modes of these degree-four integrands exactly.
    rt = arb(2).sqrt()
    circle = [(rt, 0), (1, 1), (0, rt), (-1, 1), (-rt, 0), (-1, -1), (0, -rt), (1, -1)]
    grid = [(arb(x), arb(y)) for x, y in circle]
    origin = [(arb(0), arb(0))]

    def average(u, v):
        tang = [arb(0), arb(0)]
        radial = [arb(0), arb(0)]
        for (q0, p0), (q1, p1) in product(u, v):
            x = [q0, q1, p0, p1]
            X = bilinear(A, x, x)
            S = bilinear(W, x, x)
            # BCH on point maps yields Y + (DX X_S - DX_S X)/2.
            K = [b + a - w for b, a, w in zip(cubic(Y, x), bilinear(A, x, S), bilinear(W, x, X))]
            for i in MODES:
                tang[i] += x[i] * K[i + 2] - x[i + 2] * K[i]
                radial[i] += x[i] * K[i] + x[i + 2] * K[i + 2]
        # Active planes have I=1. Divide by 2I and by 2*pi.
        scale = 4 * arb.pi() * len(u) * len(v)
        return [z / scale for z in tang], [z / scale for z in radial]

    single = [average(grid, origin), average(origin, grid)]
    both = average(grid, grid)

    def extract(part):
        return rows(
            2, lambda i, j: single[i][part][i] if i == j else both[part][i] - single[i][part][i]
        )

    # For q+ip, the frequency correction is angular - i*radial.
    return extract(0), extract(1)


def determinant(D):
    return D[0][0] * D[1][1] - D[0][1] * D[1][0]


def flatten(D):
    return [x for r in D for x in r]


def twist(Z, R, A0, B0, checks, res):
    J = form()
    left = R.transpose() * (-J * Z.transpose() * J)
    A = transform(A0, Z, left, PAIRS)
    B = transform(B0, Z, left, TRIPLES)
    Y = cubic_log(A, B)
    H3, g3 = integrate_vector(A, TRIPLES, checks)
    H4, g4 = integrate_vector(Y, QUARTETS, checks)
    W = lie_generator(H3, R, checks, res)
    avg, hess = action_hessian(A, H4, W)
    D, radial = phase_drift(A, Y, W)
    reality = rows(2, lambda i, j: -radial[i][j])
    symmetry = D[0][1] - D[1][0]
    diffs = rows(2, lambda i, j: D[i][j] - hess[i][j])
    for i in MODES:
        for j in MODES:
            checks.test(
                f"D{i + 1}{j + 1} angular vs Hamiltonian",
                zero_test([diffs[i][j]]),
                [D[i][j], hess[i][j]],
            )
    checks.test("D12 - D21 (unconstrained)", zero_test([symmetry]), symmetry)
    checks.test("reality, imaginary parts row 1", zero_test(reality[0]), reality[0])
    checks.test("reality, imaginary parts row 2", zero_test(reality[1]), reality[1])
    det = determinant(D)
    dh = determinant(hess)
    checks.test("det D, angular drift", det.is_finite() and (det < 0 or det > 0), det)
    checks.test("det D, Hamiltonian Hessian", dh.is_finite() and (dh < 0 or dh > 0), dh)
    checks.test("two determinants overlap", zero_test([det - dh]), det - dh)
    res.update(
        hamiltonian_log_defects=[g3, g4],
        average_H4=avg,
        D_hessian=hess,
        det_hessian=dh,
        D=D,
        D_imag=reality,
        D_minus_hessian=diffs,
        symmetry_gap=symmetry,
        detD=det,
    )
    return D, hess


def regression(T, D, hess, checks, res):
    must(T is not None and T > 0, "missing positive period")
    factor = (T / (2 * arb.pi())).root(3)

    def scaled(A):
        return [x * factor for x in flatten(A)] + [determinant(A) * factor * factor]

    drift, action = scaled(D), scaled(hess)
    labels = ["D11", "D12", "D21", "D22", "detD"]
    for k, (lo, hi) in enumerate(LIMITS):
        # Require full inclusion in the printed intervals, for BOTH readouts.
        good = all(arb(lo) < z < arb(hi) for z in (drift[k], action[k]))
        checks.test(f"2pi {labels[k]} inside [{lo},{hi}]", good, [drift[k], action[k]])
    res["scaled_2pi"] = dict(
        period=T,
        factor=factor,
        order=labels,
        D_and_det=drift,
        hessian_and_det=action,
        printed=list(LIMITS),
    )


def compute(raw, n, checks, res):
    L, A, B, T = read_input(raw, n)
    s, alpha = spectrum(L, checks, res)
    Z, R, upper = planes(L, s, checks, res)
    divisors(alpha, upper, checks, res)
    D, hess = twist(Z, R, A, B, checks, res)
    if n == 1:
        regression(T, D, hess, checks, res)


def compare(raw, jet_hash, checks, res):
    # Read the reference after and outside compute(). Never widen, intersect
    # or select a basis based on the reference intervals.
    ref = json.loads(raw, object_pairs_hook=unique_keys)
    reference = {"torsion_sha256": hashlib.sha256(raw).hexdigest()}
    res["comparison"] = reference
    if "jet_sha256" in ref:
        checks.test(
            "reference linked to this jet", ref["jet_sha256"] == jet_hash, ref["jet_sha256"]
        )
    for name in ("s", "alpha"):
        must(isinstance(ref[name], list) and len(ref[name]) == 2, name + " reference size")
        flags = [covers(x, p) for x, p in zip(res[name], ref[name], strict=True)]
        reference[name + "_contained"] = flags
        checks.test(
            f"delivered {name} fully contained", all(flags), [enclose(p) for p in ref[name]]
        )
    checks.test("Krein signs agree", res["sigma"] == ref["sigma"], ref["sigma"])
    D = ref["D"]
    must(len(D) == 2 and all(len(r) == 2 for r in D), "D reference size")
    reference["D_overlap"] = rows(2, lambda i, j: overlaps(res["D"][i][j], D[i][j]))
    reference["D_hessian_overlap"] = rows(
        2, lambda i, j: overlaps(res["D_hessian"][i][j], D[i][j])
    )
    for i, j in product(MODES, repeat=2):
        ok = reference["D_overlap"][i][j] and reference["D_hessian_overlap"][i][j]
        checks.test(f"D{i + 1}{j + 1} both overlap delivered", ok, enclose(D[i][j]))
    flags = [overlaps(res[k], ref["detD"]) for k in ("detD", "det_hessian")]
    reference["detD_overlap"], reference["det_hessian_overlap"] = flags
    checks.test("both det D overlap delivered", all(flags), enclose(ref["detD"]))
    reference["delivered"] = {k: ref[k] for k in ("s", "alpha", "sigma", "D", "detD")}


def run(n, folder):
    ctx.prec = PREC
    start = time.perf_counter_ns()
    checks = Checks()
    path = folder / f"twist_independent{n}.json"
    res = dict(
        row=n,
        scope=SCOPE,
        precision_bits=PREC,
        python_flint=flint.__version__,
        python=platform.python_version(),
        flint=getattr(flint, "__FLINT_VERSION__", "unknown"),
        method="real spectral planes, real Lie logarithm and angle average",
        conventions={
            "interval": "[lower,upper] rational strings",
            "s_alpha_k": "increasing s",
            "D": "decreasing s, unconstrained angular projection",
            "D_hessian": "second readout, Hessian of averaged quartic divided by 2 pi",
            "mu": "upper modes in decreasing s order, then their conjugates",
            "divisor_output": "zero-based",
            "average_H4": ["I1^2", "I1 I2", "I2^2"],
        },
    )
    try:
        raw = (folder / f"jet{n}.json").read_bytes()
        res["jet_sha256"] = hashlib.sha256(raw).hexdigest()
        compute(raw, n, checks, res)
        reference = (folder / f"torsion{n}.json").read_bytes()
        compare(reference, res["jet_sha256"], checks, res)
    except Exception as exc:
        checks.test("unable to complete", False, f"{type(exc).__name__}: {exc}")
    success = all(t["pass"] for t in checks.results)
    res.update(
        status="PASS" if success else "FAIL",
        checks=checks.results,
        elapsed_ns=time.perf_counter_ns() - start,
    )
    try:
        data = encode(res)
    except Exception as exc:
        success = False
        checks.test("finite rational output", False, str(exc))
        data = {"row": n, "status": "FAIL", "scope": SCOPE, "error": str(exc)}
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)
    checks.show(n)
    print(
        "PASS" if success else "FAIL",
        "  row",
        n,
        "  elapsed",
        res["elapsed_ns"] // 1000000,
        "ms   ",
        path.name,
    )
    return success


def main():
    parser = argparse.ArgumentParser(description="Independent real Hamiltonian twist check")
    parser.add_argument("rows", nargs="*", type=int, metavar="ROW", help="1, 6 or both (default)")
    parser.add_argument(
        "--dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="directory containing the four JSON files",
    )
    args = parser.parse_args()
    if any(n not in (1, 6) for n in args.rows):
        parser.error("supported rows are 1 and 6")
    rc = 0
    for n in dict.fromkeys(args.rows or [1, 6]):
        try:
            if not run(n, args.dir):
                rc = 1
        except Exception as exc:
            print(f"FAIL row {n}: {type(exc).__name__}: {exc}", file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
