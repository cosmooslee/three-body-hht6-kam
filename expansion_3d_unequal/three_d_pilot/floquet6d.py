"""Floquet data of the 6x6 symplectic monodromy of O9(1.0) (from
monodromy6d_raw.json):

  - characteristic polynomial (palindromic degree 6),
  - the cubic in s = lambda + 1/lambda -> three real roots s_i in (-2,2),
  - angles alpha_i = arccos(s_i/2)/(2 pi)  (cycles per return),
  - lambda_i = s_i/2 +/- i sqrt(1 - s_i^2/4)  (|lambda| = 1),
  - Krein signs sigma_i = sign Im omega(v_i, conj(v_i)) with omega the
    symplectic form of the canonical pair order (a,c,Z,pa,pc,phi).

mpmath at 60 decimal digits.
"""
from __future__ import annotations

import json

import mpmath as mp


def omega(x, y):
    return sum(x[i] * y[i + 3] - x[i + 3] * y[i] for i in range(3))


def main():
    mp.mp.dps = 60
    d = json.load(open("monodromy6d_raw.json"))
    J = mp.matrix([[mp.mpf(s) for s in row] for row in d["J"]])
    n = 6
    I = mp.eye(n)
    tr1 = sum(J[i, i] for i in range(n))
    J2 = J * J
    tr2 = sum(J2[i, i] for i in range(n))
    J3 = J2 * J
    tr3 = sum(J3[i, i] for i in range(n))
    # det(xI - J) = x^6 + c1 x^5 + c2 x^4 + c3 x^3 + c2 x^2 + c1 x + 1
    c1 = -tr1
    c2 = (tr1 * tr1 - tr2) / 2
    c3 = -(tr1 ** 3 - 3 * tr1 * tr2 + 2 * tr3) / 6
    print("palindromic char poly coeffs:")
    print("  c1 =", mp.nstr(c1, 40))
    print("  c2 =", mp.nstr(c2, 40))
    print("  c3 =", mp.nstr(c3, 40))
    # cubic in s
    A = mp.mpf(1)
    B = c1
    C = c2 - 3
    D = c3 - 2 * c1
    roots = mp.polyroots([A, B, C, D], maxsteps=200, extraprec=300)
    print("cubic roots s:")
    s_list = []
    for r in roots:
        print("  ", mp.nstr(r, 45), " imag=", mp.nstr(r.imag, 5))
        if abs(r.imag) < mp.mpf("1e-40"):
            s_list.append(r.real)
    s_list.sort()
    assert len(s_list) == 3
    alphas = []
    lam = []
    for s in s_list:
        if not (-2 < s < 2):
            raise SystemExit("root outside (-2,2): non-elliptic")
        a = mp.acos(s / 2) / (2 * mp.pi)
        alphas.append(a)
        lam.append(mp.mpc(s / 2, mp.sqrt(1 - s * s / 4)))
    # Krein signs via eigenvectors (mpmath eig)
    E, ER = mp.eig(J)
    Jsym = mp.zeros(n)
    for i in range(3):
        Jsym[i, i + 3] = 1
        Jsym[i + 3, i] = -1
    sig = []
    lams = []
    for la in lam:
        # find eigenvalue closest to la
        idx = min(range(n), key=lambda k: abs(E[k] - la))
        v = [ER[i, idx] for i in range(n)]
        vc = [mp.conj(z) for z in v]
        W = omega(v, vc)
        sg = 1 if W.imag > 0 else -1
        sig.append(sg)
        # check eigenvalue
        lams.append(E[idx])
        print("lambda", mp.nstr(E[idx], 35), " |l|-1=", mp.nstr(abs(E[idx]) - 1, 5),
              " Im omega(v,v*)=", mp.nstr(W.imag, 12), " sigma=", sg)
    out = dict(
        c1=str(c1), c2=str(c2), c3=str(c3),
        s=[str(x) for x in s_list],
        alpha=[str(a) for a in alphas],
        alpha_float=[float(a) for a in alphas],
        lambda_real=[str(l.real) for l in lam],
        lambda_imag=[str(l.imag) for l in lam],
        sigma=sig,
        symplectic_residual=d["symplectic_residual"],
        det_minus_1=d["det_minus_1"],
        x6star=d["x6star"],
        J=d["J"],
    )
    with open("floquet6d_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("alphas (cycles/return):", [mp.nstr(a, 25) for a in alphas])
    print("sigma:", sig)
    # order by alpha
    print("sorted by alpha:")
    for a, sg in sorted(zip(alphas, sig)):
        print("   alpha =", mp.nstr(a, 30), " sigma =", sg)


if __name__ == "__main__":
    main()
