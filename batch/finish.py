"""Evaluate the enclosed normal form on a validated jet file.

Port of `astra_delivery/HHT6/finish.py` for the batch pipeline:
* `require_twist=False`, so that an inconclusive determinant is *recorded*
  (`twist_ok` false) instead of aborting before the linear-stability and
  non-resonance data are packaged;
* no row-1 catalogue regression (that regression belongs to the release
  checksum suite, not to a per-orbit certificate);
* a failure of one of the four stages is caught and written to
  `normalform{n}.json` with its message, plus rigorous eigenvalue enclosures
  of the linear part for diagnosis.

Writes `torsion{n}.json` (success) or `normalform{n}.json` (failure).
"""

import sys, json, hashlib
from pathlib import Path
from flint import arb, acb, ctx, arb_mat, acb_mat
from kam.normalform_arb import (
    read_jet,
    torsion,
    clean,
    symplectic_check,
    M,
    Inconclusive,
)
from verify import exact_interval


def package(z):
    if isinstance(z, arb):
        return exact_interval(z)
    if isinstance(z, acb):
        return {"re": exact_interval(z.real), "im": exact_interval(z.imag)}
    if isinstance(z, (arb_mat, acb_mat)):
        return package(z.tolist())
    if isinstance(z, (list, tuple)):
        return [package(t) for t in z]
    if isinstance(z, dict):
        return {k: package(v) for k, v in z.items()}
    return z


def stage_of(message):
    if message in ("discriminant", "simple ellipticity"):
        return 2
    if message in ("order-four resonance or wide input",):
        return 3
    return 4


def finish(n):
    ctx.prec = 200
    p = Path(f"jet{n}.json")
    jet = read_jet(p)
    hashes = {
        "jet_sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
        "plan_sha256": hashlib.sha256(Path(f"plan{n}.json").read_bytes()).hexdigest(),
    }
    try:
        a = torsion(jet, True, require_twist=False)
    except Inconclusive as e:
        msg = str(e)
        F = None
        spec = {}
        try:
            F = clean(jet, False)
            symplectic_check(F)
            L = [[r[m] for m in M[1]] for r in F]
            roots, R = acb_mat(L).eig(right=True, algorithm="rump")
            spec = {"eigenvalues": package([z for z in roots])}
        except Exception as e2:  # integrity failure, keep the message
            spec = {"integrity_error": str(e2)}
        report = dict(
            row=n,
            ok=False,
            failed_stage=stage_of(msg),
            message=msg,
            **hashes,
            **spec,
        )
        Path(f"normalform{n}.json").write_text(json.dumps(report, indent=1))
        print("normal form stopped at stage", report["failed_stage"], "message:", msg)
        return report
    report = {k: v for k, v in a.items() if k not in ("G", "New3")}
    report.update(hashes)
    report["ok"] = True
    report["failed_stage"] = None
    print("det endpoints", a["detD"].lower(), a["detD"].upper())
    print("s", a["s"], "divisor_min", a["divisor_min"], "twist_ok", a["twist_ok"])
    Path(f"torsion{n}.json").write_text(json.dumps(package(report), indent=1))
    return a


if __name__ == "__main__":
    finish(int(sys.argv[1]))
