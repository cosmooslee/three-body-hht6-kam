"""Optional isolation, negative and known-answer tests. Run python test_verify_twist.py."""

import hashlib
import itertools
import json
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
import unittest

from flint import arb, ctx
import verify_twist as vt

ROOT = Path(__file__).resolve().parent


def synthetic(H):
    """Truncate P^{-1} R Phi_H P over the rationals at order three.

    P is the momentum shear p += grad(q0^2*q1 + (q0^3-q1^3)/3).
    R has two rational rotation blocks of opposite orientations.
    Phi_H rotates the ith plane by (H I)_i. Its twist is H/(2*pi).
    """
    zero = (0,) * 4

    def add(*args):
        out = {}
        for p in args:
            for m, value in p.items():
                out[m] = out.get(m, Q(0)) + value
        return out

    def mul(*args):
        out = {zero: Q(1)}
        for r in args:
            if not isinstance(r, dict):
                r = {zero: r}
            tmp = {}
            for i, a in out.items():
                for j, b in r.items():
                    key = tuple(x + y for x, y in zip(i, j))
                    if sum(key) <= 3:
                        tmp[key] = tmp.get(key, Q(0)) + a * b
            out = tmp
        return out

    def shear(x, y):
        return [add(mul(2, x, y), mul(x, x)), add(mul(x, x), mul(-1, y, y))]

    x = [{tuple(int(i == j) for i in range(4)): Q(1)} for j in range(4)]
    q, p = x[:2], x[2:]
    g = shear(*q)
    I = [mul(Q(1, 2), add(mul(a, a), mul(b, b))) for a, b in zip(q, p)]
    v = [add(*(mul(h, t) for h, t in zip(row, I))) for row in H]
    c, d = [Q(4, 5), Q(5, 13)], [Q(3, 5), Q(-12, 13)]
    a, b = [], []
    for i in range(2):
        u = add(q[i], mul(-1, p[i], v[i]))
        w = add(p[i], g[i], mul(q[i], v[i]))
        a.append(add(mul(c[i], u), mul(-d[i], w)))
        b.append(add(mul(d[i], u), mul(c[i], w)))
    out = a + [add(w, mul(-1, t)) for w, t in zip(b, shear(*a))]
    powers = [m for m in itertools.product(range(4), repeat=4) if 1 <= sum(m) <= 3]
    F = [{"".join(map(str, m)): [str(r.get(m, 0))] * 2 for m in powers} for r in out]
    return json.dumps({"row": 6, "jet": F}).encode()


class Test(unittest.TestCase):
    def test_exact_conjugated_twist(self):
        ctx.prec = vt.PREC
        H = [[2, -3], [-3, 5]]
        checks, res = vt.Checks(), {}
        vt.compute(synthetic(H), 6, checks, res)
        self.assertTrue(all(r["pass"] for r in checks.results))
        self.assertEqual(res["sigma"], [1, -1])
        for name in ("D", "D_hessian"):
            for i, j in itertools.product(range(2), repeat=2):
                self.assertTrue(res[name][i][j].contains(H[i][j] / (2 * arb.pi())))
        for name in ("detD", "det_hessian"):
            self.assertTrue(res[name].contains(1 / (4 * arb.pi() ** 2)))

    def test_conjugated_zero_twist(self):
        ctx.prec = vt.PREC
        checks, res = vt.Checks(), {}
        vt.compute(synthetic([[0, 0], [0, 0]]), 6, checks, res)
        self.assertTrue(res["detD"].contains(0) and res["det_hessian"].contains(0))
        self.assertEqual(
            [r["name"] for r in checks.results if not r["pass"]],
            ["det D, angular drift", "det D, Hamiltonian Hessian"],
        )

    def test_clean_room_and_corruption(self):
        with tempfile.TemporaryDirectory() as directory:
            wd = Path(directory)
            for name in (
                "verify_twist.py",
                "jet1.json",
                "torsion1.json",
                "jet6.json",
                "torsion6.json",
            ):
                shutil.copyfile(ROOT / name, wd / name)

            def run(expected):
                cp = subprocess.run(
                    [sys.executable, "verify_twist.py"],
                    cwd=wd,
                    text=True,
                    capture_output=True,
                    timeout=60,
                )
                self.assertEqual(cp.returncode, expected, cp.stdout + cp.stderr)
                r1, r6 = (
                    json.loads((wd / f"twist_independent{n}.json").read_bytes()) for n in (1, 6)
                )
                self.assertEqual(r1["status"], "PASS")
                self.assertEqual(r6["status"], "FAIL" if expected else "PASS")
                return r1, r6

            a, b = run(0)
            for r in (a, b):
                self.assertEqual(len(r["angle_gaps"]), 40)
                self.assertEqual(len(r["quadratic_divisors"]), 40)
                self.assertEqual(sum(len(g["gaps_n_minus2_to_2"]) for g in r["angle_gaps"]), 200)
                self.assertTrue(all(Q(g["modulus"][0]) > 0 for g in r["quadratic_divisors"]))
                self.assertTrue(
                    all(Q(v[0]) > 0 for g in r["angle_gaps"] for v in g["gaps_n_minus2_to_2"])
                )
                for name in ("detD", "det_hessian"):
                    lo, hi = map(Q, r[name])
                    self.assertTrue(lo <= hi < 0)
                for name in ("s", "alpha"):
                    for z, w in zip(r[name], r["comparison"]["delivered"][name]):
                        self.assertTrue(Q(z[0]) <= Q(w[0]) <= Q(w[1]) <= Q(z[1]))

            t, j = wd / "torsion6.json", wd / "jet6.json"
            ref = json.loads(t.read_bytes())
            ref["D"][0][1] = ["0", "0"]
            ref["s"][0] = ["-1", "1"]
            ref["detD"] = ["0", "0"]
            t.write_text(json.dumps(ref))
            _, bad = run(1)
            self.assertEqual(sum(not c["pass"] for c in bad["checks"]), 3)
            for k in b.keys() - {"comparison", "elapsed_ns", "status", "checks"}:
                self.assertEqual(b[k], bad[k], k)

            ref = json.loads((ROOT / t.name).read_bytes())
            jet = json.loads(j.read_bytes())
            jet["jet"][0]["3000"] = ["0", "0"]
            j.write_text(json.dumps(jet))
            ref["jet_sha256"] = hashlib.sha256(j.read_bytes()).hexdigest()
            t.write_text(json.dumps(ref))
            _, bad = run(1)
            self.assertTrue(
                any(c["name"].startswith("log degree 3") and not c["pass"] for c in bad["checks"])
            )
            del jet["jet"][0]["3000"]
            j.write_text(json.dumps(jet))
            _, bad = run(1)
            self.assertIn("34 different monomials", bad["checks"][-1]["value"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
