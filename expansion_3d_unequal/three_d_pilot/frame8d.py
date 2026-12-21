"""Common setup for the 8D chart pipeline: O9(1.0) refined data, orthonormal
sphere frame (optimized so that max_t |M(t).f3| = 0.901 mu on the orbit),
energy, angular momentum, section point x6*.
"""
from __future__ import annotations

import json
import hashlib

from flint import arb, ctx

import chart3d as C
import chart8d as C8
from monodromy6d import ArbMasses, jacobi12_from_params
from section6d import Section6D

F3_RAW = ["-0.559418786", "1.8e-10", "-0.828885168"]


def load_frame(bits=200, save=False):
    ctx.prec = bits
    ma = ArbMasses()
    d = json.load(open("o9_refined.json"))
    p = [arb(d["refined"][k]) for k in ("z0", "vx", "vy", "vz", "T")]
    T = p[4]
    y0 = jacobi12_from_params(p)
    q0, p0, M0 = C.chart_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    E = C.H(q0, p0, M0, ma)
    r, v = C.rv_from_jacobi(y0[0:3], y0[3:6], y0[6:9], y0[9:12], ma)
    ms = (ma.m1, ma.m2, ma.m3)
    L0 = [sum(ms[i] * C._cross(r[i], v[i])[k] for i in range(3)) for k in range(3)]
    mu = C._sqrt(C._dot(L0, L0))
    f3raw = [arb(t) for t in F3_RAW]
    sec = Section6D(ma, E, L0, f3raw)
    sec.set_axis_from_M(M0)
    fr = C8.Frame8(ma, sec.mu, sec.f1, sec.f2, sec.f3)
    x6star = [q0[0], q0[2], sec.Zstar, p0[0], p0[2], arb(0)]
    import section8d as S8
    y8star = S8.embed8(x6star, fr, E)
    out = dict(fr=fr, ma=ma, E=E, L0=L0, mu=sec.mu, T=T, y0=y0, sec=sec,
               x6star=x6star, y8star=y8star)
    if save:
        data = dict(
            f1=[str(x) for x in fr.f1], f2=[str(x) for x in fr.f2], f3=[str(x) for x in fr.f3],
            mu=str(mu), E=str(E), L0=[str(x) for x in L0], T=str(T),
            x6star=[str(x) for x in x6star], y8star=[str(x) for x in y8star],
            f3_raw=F3_RAW,
        )
        open("frame8d.json", "w").write(json.dumps(data, indent=1))
    return out


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()
