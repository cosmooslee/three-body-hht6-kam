"""Generalized finish8d for any orbit tag (normal form + certificate).

Copies jet_<tag>.json / plan.json / frame.json / refined.json into the names
finish8d.py expects (inside the orbit directory), runs finish8d.finish() and
finish8d.build_certificate(), patches the orbit metadata, and writes
orbits/<tag>/cert_<tag>.json.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "three_d_pilot"
for q in (str(HERE), str(PILOT)):
    if q not in sys.path:
        sys.path.insert(0, q)

import finish8d  # noqa: E402
import multi_pipeline as MP  # noqa: E402


def finish_orbit(tag):
    reg = MP.load_registry()
    meta = reg[tag]
    d = MP.odir(tag)
    # alias files for finish8d.py
    for src, dst in ((d / f"jet_{tag}.json", d / "jet8d.json"),
                     (d / "plan.json", d / "plan8d.json"),
                     (d / "frame.json", d / "frame8d.json"),
                     (d / "refined.json", d / "o9_refined.json")):
        if not src.exists():
            raise FileNotFoundError(src)
        shutil.copyfile(src, dst)
    old = os.getcwd()
    os.chdir(d)
    try:
        report, data = finish8d.finish()
        cert = finish8d.build_certificate(report, data)
    finally:
        os.chdir(old)
    name = f"O_{meta['idx']}({meta['m3']})"
    m3 = float(meta["m3"]) if float(meta["m3"]) != int(float(meta["m3"])) else int(float(meta["m3"]))
    cert["orbit"] = dict(
        name=name, tag=tag,
        source=f"Li & Liao 2025 arXiv:2508.08568 (m1=m2=1, m3={meta['m3']})",
        masses=[1, 1, m3],
        angular_momentum_mu=cert["orbit"].get("angular_momentum_mu"),
        energy=cert["orbit"].get("energy"),
        f3_raw=meta["f3_raw"],
    )
    cert["pipeline"] = ("three-body-kam/expansion_3d_unequal/three_d_c_engine "
                        "(C engine _fast8d: series_ext + fixed8; 8D SO(3)-reduced chart)")
    cert["note"] = cert["note"].replace("O9(1.0)", name)
    hashes = {}
    for key in ("plan.json", "jet_%s.json" % tag, "birkhoff8d_results.json", "frame.json", "refined.json"):
        p = d / key
        if p.exists():
            import hashlib
            hashes[key] = hashlib.sha256(p.read_bytes()).hexdigest()
    cert["hashes"] = hashes
    out = d / f"cert_{tag}.json"
    out.write_text(json.dumps(finish8d.package(cert), indent=1))
    print(f"[{tag}] verdict:", cert["verdict"], cert["stage_verdicts"])
    return cert


if __name__ == "__main__":
    finish_orbit(sys.argv[1])
