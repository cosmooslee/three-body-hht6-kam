#!/usr/bin/env python3
"""Row-10 stage-4 re-check at higher precision.

The delivered `astra_delivery/HHT6/verify_twist.py` is loaded byte for byte
(sha256 recorded); the only thing changed is its module-level evaluation
constant PREC, which `run()` copies into `flint.ctx.prec`.  Inputs (jet10.json,
torsion10.json) are copied into a scratch folder so the evidence in
batch_results/work/row010 is not overwritten.
"""
import hashlib
import importlib.util
import json
import shutil
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path("/workspace/three-body-kam")
HHT6 = ROOT / "astra_delivery" / "HHT6"
SRC = ROOT / "batch_results" / "work" / "row010"
HERE = Path(__file__).resolve().parent
BITS = [int(x) for x in (sys.argv[1:] or ["512"])]


def load():
    spec = importlib.util.spec_from_file_location("verify_twist_hp", HHT6 / "verify_twist.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def f(x):
    lo, hi = (Fraction(v) for v in x)
    return float(lo), float(hi)


out = {}
for bits in BITS:
    folder = HERE / f"bits{bits}"
    folder.mkdir(parents=True, exist_ok=True)
    for k in ("jet", "torsion"):
        dst = folder / f"{k}10.json"
        if not dst.exists():
            shutil.copyfile(SRC / f"{k}10.json", dst)
    mod = load()
    mod.PREC = bits
    ok = mod.run(10, folder)
    data = json.loads((folder / "twist_independent10.json").read_text())
    checks = data.get("checks") or []
    failed = [c["name"] for c in checks if not c.get("pass")]
    det = data.get("detD")
    dh = data.get("det_hessian")
    rec = dict(
        bits=bits,
        verifier=str((HHT6 / "verify_twist.py").relative_to(ROOT)),
        verifier_sha256=hashlib.sha256((HHT6 / "verify_twist.py").read_bytes()).hexdigest(),
        change="module constant PREC set to this bit size at load time; no source edit",
        status=data.get("status"),
        pass_=bool(ok),
        checks_pass=sum(1 for c in checks if c.get("pass")),
        checks=len(checks),
        failed_checks=failed,
        detD_angular=f(det) if det else None,
        detD_hessian=f(dh) if dh else None,
        detD_angular_width=(f(det)[1] - f(det)[0]) if det else None,
        detD_hessian_width=(f(dh)[1] - f(dh)[0]) if dh else None,
        elapsed_ms=(data.get("elapsed_ns") or 0) // 1000000,
    )
    reference = data.get("reference")
    if isinstance(reference, dict) and reference.get("delivered"):
        rec["delivered_detD"] = f(reference["delivered"]["detD"])
    out[str(bits)] = rec
    print(json.dumps(rec, indent=1))

(HERE / "row10_twist_higher_bits.json").write_text(json.dumps(out, indent=1))
