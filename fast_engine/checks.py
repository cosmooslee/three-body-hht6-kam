"""Regression and refusal tests. Does not revalidate a chain from a jet file."""

from flint import arb, ctx
from kam.normalform_arb import *
from finish import finish


def must_fail(fn):
    try:
        fn()
    except (ValueError, ArithmeticError):
        return
    raise AssertionError("expected failure")


def tests():
    ctx.prec = 200
    a = finish(1)
    need(a["sigma"] == [1, -1], "regression signs")
    z = read_jet("jet1.json")
    u = lambda q: [r.copy() for r in q]
    bad = u(z)
    del bad[3][M[3][-1]]
    must_fail(lambda: torsion(bad))
    bad = u(z)
    bad[1][M[2][0]] += 1
    must_fail(lambda: torsion(bad))

    # Pure rotations have D=0. Order-four checks reject a 1:4 resonance.
    def rotations(c):
        s = [(1 - x * x).sqrt() for x in c]
        return [
            {M[1][i]: c[i % 2], M[1][(i + 2) % 4]: s[i % 2] * (1 if i < 2 else -1)}
            for i in range(4)
        ]

    r = rotations([arb("0.7"), arb("-0.2")])
    need(not torsion(r, sparse=True, require_twist=False)["twist_ok"], "zero twist")
    must_fail(lambda: torsion(r, sparse=True))
    must_fail(lambda: torsion(rotations([arb(0), arb("0.7")]), sparse=True, require_twist=False))
    # For a fixed cubic centre, an imposed uniform radius must reach d and D.
    wide = u(z)
    for r in wide:
        for m in M[3]:
            r[m] = r[m].mid() + arb(0, arb("0.001"))
    w = torsion(wide)
    need(w["detD"].contains(a["detD"]) and w["detD"].rad() > arb(".001"), "lost cubic radii")
    print("All normal-form regression and refusal tests passed.")


if __name__ == "__main__":
    tests()
