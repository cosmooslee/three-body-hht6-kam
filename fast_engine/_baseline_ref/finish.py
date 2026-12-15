"""Evaluate the normal form on a validated jet file and save rational intervals."""

import sys, json, hashlib
from pathlib import Path
from flint import arb, acb, ctx, fmpq, acb_mat
from kam.normalform_arb import read_jet, torsion, need
from verify import exact_interval


def package(z):
    if isinstance(z, arb):
        return exact_interval(z)
    if isinstance(z, acb):
        return {"re": exact_interval(z.real), "im": exact_interval(z.imag)}
    if isinstance(z, acb_mat):
        return package(z.tolist())
    if isinstance(z, (list, tuple)):
        return [package(t) for t in z]
    if isinstance(z, dict):
        return {k: package(v) for k, v in z.items()}
    return z


def finish(n):
    ctx.prec = 200
    p = Path(f"jet{n}.json")
    a = torsion(read_jet(p), True)
    report = {k: v for k, v in a.items() if k not in ("G", "New3")}
    report["jet_sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
    report["plan_sha256"] = hashlib.sha256(Path(f"plan{n}.json").read_bytes()).hexdigest()
    print("det endpoints", a["detD"].lower(), a["detD"].upper())
    if n == 1:
        data = json.loads(p.read_text())
        T = arb(fmpq(data["period"][0])).union(arb(fmpq(data["period"][1])))
        scale = (T / (2 * arb.pi())).root(3)
        values = [*a["D"][0], *a["D"][1], a["detD"]]
        reg = [v * scale for v in values[:4]] + [values[4] * scale * scale]
        for v, x in zip(values, ["-37.524349", "3.502161", "3.502161", "0.080959", "-15.303079"]):
            need(abs(v - arb(x)) < arb("0.0000005"), "catalogue regression")
        for v, l, h in zip(
            reg,
            ["-37.610", "3.510", "3.510", "0.081", "-15.373"],
            ["-37.609", "3.511", "3.511", "0.082", "-15.372"],
        ):
            need(arb(l) < v and v < arb(h), "Kapela-Simo regression")
        print("period 2 pi", reg)
        report["scaled_2pi"] = reg
    Path(f"torsion{n}.json").write_text(json.dumps(package(report), indent=1))
    return a


if __name__ == "__main__":
    finish(int(sys.argv[1]))
