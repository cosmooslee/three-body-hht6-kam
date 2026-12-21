"""8D SO(3)-reduced spatial three-body chart in canonical coordinates

    y = (a, b, c, pa, pb, pc, Z, phi)

with the sphere chart  M = sqrt(mu^2 - Z^2) (cos(phi) f1 + sin(phi) f2) + Z f3
on the leaf |M| = mu.  {Z, phi} = 1, so (a,pa),(b,pb),(c,pc),(Z,phi) are
canonical pairs.

The vector field is the chart3d (q,p,M) field transported to (Z,phi):
    Zdot   = Mdot . f3
    phidot = Mdot . e_phi / r,   e_phi = cos(phi) f2 - sin(phi) f1,
                                 r = sqrt(mu^2 - Z^2)
with M = M(Z,phi) (|M| = mu holds identically) and Mdot = M x omega.

All functions are duck-typed over float / arb / acb / RElem(R6) / Multi8 /
Dual(algebra): the only non-algebraic pieces are sqrt, sin, cos, which are
dispatched through `_sqrt`, `_sin`, `_cos` below.
"""
from __future__ import annotations

import math

import chart3d as C


def _sqrt(a):
    s = getattr(a, "sqrt", None)
    if s is not None:
        return s()
    return C._sqrt(a)


def _sin(a):
    if hasattr(a, "sin"):
        return a.sin()
    if hasattr(a, "ctx") and hasattr(a, "v"):      # RElem: degree <= 3 in the ring
        from flint import arb
        ctx = a.ctx
        x0 = a.v[0]
        d = type(a)(ctx, [arb(0)] + list(a.v[1:]))
        d2 = d * d
        d3 = d2 * d
        # sin(x0+d) = sin x0 (1 - d^2/2) + cos x0 (d - d^3/6)
        return _alg_const(a, x0.sin()) * (1 - d2 / 2) + _alg_const(a, x0.cos()) * (d - d3 / 6)
    return math.sin(a)


def _cos(a):
    if hasattr(a, "cos"):
        return a.cos()
    if hasattr(a, "ctx") and hasattr(a, "v"):
        from flint import arb
        ctx = a.ctx
        x0 = a.v[0]
        d = type(a)(ctx, [arb(0)] + list(a.v[1:]))
        d2 = d * d
        d3 = d2 * d
        return _alg_const(a, x0.cos()) * (1 - d2 / 2) - _alg_const(a, x0.sin()) * (d - d3 / 6)
    return math.cos(a)


def _alg_const(a, c):
    """Constant in the same algebra as a (RElem)."""
    if hasattr(a, "ctx") and hasattr(a, "v"):
        ctx = a.ctx
        return type(a)(ctx, ctx.const(c))
    return c


class Frame8:
    """Constants of the 8D chart: mass coefficients, mu, sphere frame."""

    __slots__ = ("m", "mu", "f1", "f2", "f3")

    def __init__(self, m, mu, f1, f2, f3):
        self.m = m
        self.mu = mu
        self.f1 = list(f1)
        self.f2 = list(f2)
        self.f3 = list(f3)


def sphere_M(z, ph, fr):
    """Body-frame angular momentum M(Z,phi) on |M| = mu."""
    r = _sqrt(fr.mu * fr.mu - z * z)
    co = _cos(ph)
    si = _sin(ph)
    return [r * (co * fr.f1[i] + si * fr.f2[i]) + z * fr.f3[i] for i in range(3)]


def vecfield8(y, fr):
    """8D chart vector field; returns [adot, bdot, cdot, padot, pbod, pcdot, Zdot, phidot]."""
    a, b, c, pa, pb, pc, z, ph = y
    m = fr.m
    M = sphere_M(z, ph, fr)
    qd, pd, Md, om = C.vecfield([a, b, c], [pa, pb, pc], M, m)
    co = _cos(ph)
    si = _sin(ph)
    ephi = [co * fr.f2[i] - si * fr.f1[i] for i in range(3)]
    r = _sqrt(fr.mu * fr.mu - z * z)
    zdot = Md[0] * fr.f3[0] + Md[1] * fr.f3[1] + Md[2] * fr.f3[2]
    phidot = (Md[0] * ephi[0] + Md[1] * ephi[1] + Md[2] * ephi[2]) / r
    return [qd[0], qd[1], qd[2], pd[0], pd[1], pd[2], zdot, phidot]


def H8(y, fr):
    a, b, c, pa, pb, pc, z, ph = y
    M = sphere_M(z, ph, fr)
    return C.H([a, b, c], [pa, pb, pc], M, fr.m)


# ---------------------------------------------------------------- extended 17D
# Polynomial extended field (no division / sqrt / trig): state
#   (a,b,c,pa,pb,pc,Z,phi, wa,wc,wI,G13,G23,R,WR,SN,CS)
# with wa=1/a, wc=1/c, wI=1/I33, G13=1/d13, G23=1/d23, R=sqrt(mu^2-Z^2),
# WR=1/R, SN=sin(phi), CS=cos(phi).
# The ODE for the 8 chart coordinates is identical; the 9 extra variables obey
# their induced ODEs (each relation is an invariant of the extended system).

def init_ext(y, fr):
    """Extended 17D initial value (same algebra) from the 8D chart state."""
    a, b, c, pa, pb, pc, z, ph = y
    m = fr.m
    mu = fr.mu
    I33 = m.mu12 * a * a + m.mu3 * (b * b + c * c)
    s13 = (m.c13 * a - b) * (m.c13 * a - b) + c * c
    s23 = (m.c23 * a + b) * (m.c23 * a + b) + c * c
    r = _sqrt(mu * mu - z * z)
    return [a, b, c, pa, pb, pc, z, ph,
            1 / a, 1 / c, 1 / I33, 1 / _sqrt(s13), 1 / _sqrt(s23),
            r, 1 / r, _sin(ph), _cos(ph)]


def vecfield8_ext(Y, fr):
    """17D polynomial extended vector field, direct (structured) form.

    Works for any algebra with +,-,* (float, arb, acb, Dual, Multi8)."""
    m = fr.m
    mu12, mu3, c13, c23 = m.mu12, m.mu3, m.c13, m.c23
    (a, b, c, pa, pb, pc, z, ph, wa, wc, wI, g13, g23, r, wr, sn, cs) = Y
    f1, f2, f3 = fr.f1, fr.f2, fr.f3
    # body-frame angular momentum M = r (cs f1 + sn f2) + z f3
    M0 = r * (cs * f1[0] + sn * f2[0]) + z * f3[0]
    M1 = r * (cs * f1[1] + sn * f2[1]) + z * f3[1]
    M2 = r * (cs * f1[2] + sn * f2[2]) + z * f3[2]
    I33 = mu12 * a * a + mu3 * (b * b + c * c)
    u1 = ((mu12 * a * a + mu3 * b * b) * M0 + mu3 * b * c * M1) * wa * wa * wc * wc / (mu12 * mu3)
    u2 = (b * M0 + c * M1) * wa * wa * wc / (mu12)
    u3 = M2 * wI
    pi1 = pa
    pi2 = pb - (-mu3 * c) * u3
    pi3 = pc - (mu3 * b) * u3
    # qdot
    qd1 = pi1 / mu12
    # qd2 = [(I33 - mu3 b^2) pi2 - mu3 b c pi3] wa^2 / (mu3 mu12)
    qd2 = ((I33 - mu3 * b * b) * pi2 - mu3 * b * c * pi3) * wa * wa / (mu3 * mu12)
    qd3 = (-mu3 * b * c * pi2 + (I33 - mu3 * c * c) * pi3) * wa * wa / (mu3 * mu12)
    # pd = -dH/dq + dU/dq
    # dHkin/dq terms derived symbolically (m1=m2=m3=1 form kept general below via
    # direct expressions in q,p,M evaluated with the extended inverses).
    # Hkin = 1/2 M.u + 1/2 pi^T G^{-1} pi
    # We compute -dH/dq via forward-mode Dual over the *8D chart* expressions with
    # (a,b,c) as variables and p, M constant?  Here instead use the closed forms:
    #   G^{-1} quadratic form:  pi2^2 * A2 + pi3^2 * A3 + pi2*pi3 * A23
    # with A2 = G33/detG, A3 = G22/detG, A23 = -2 G23/detG, and
    #   detG = mu3^2 mu12 a^2 wI;  G33 = mu3 (1 - mu3 b^2 wI),
    #   G22 = mu3 (1 - mu3 c^2 wI), G23 = mu3^2 b c wI.
    # Hkin = 1/2 (M0 u1 + M1 u2 + M2 u3) + 1/2 (pi1^2/mu12 + H2)
    # d/da [1/2 M.u] via explicit u1,u2,u3 derivatives
    K1 = wa * wa * wc * wc / (mu12 * mu3)
    N1 = (mu12 * a * a + mu3 * b * b) * M0 + mu3 * b * c * M1
    du1_da = 2 * mu12 * a * M0 * K1 + N1 * (-2 * K1 * wa)
    du1_db = (2 * mu3 * b * M0 + mu3 * c * M1) * K1
    du1_dc = (mu3 * b * M1) * K1 + N1 * (-2 * K1 * wc)
    K2 = wa * wa * wc / mu12
    N2 = b * M0 + c * M1
    du2_da = N2 * (-2 * K2 * wa)
    du2_db = M0 * K2
    du2_dc = M1 * K2 + N2 * (-K2 * wc)
    du3_da = M2 * (-wI * wI) * (2 * mu12 * a)
    du3_db = M2 * (-wI * wI) * (2 * mu3 * b)
    du3_dc = M2 * (-wI * wI) * (2 * mu3 * c)
    gH1_a = (M0 * du1_da + M1 * du2_da + M2 * du3_da) / 2
    gH1_b = (M0 * du1_db + M1 * du2_db + M2 * du3_db) / 2
    gH1_c = (M0 * du1_dc + M1 * du2_dc + M2 * du3_dc) / 2
    # 1/2 pi^T G^{-1} pi = 1/2 (A2 pi2^2 + A3 pi3^2 + A23 pi2 pi3)
    # A2 = G33/detG = (mu12 a^2 + mu3 c^2) wa^2/(mu3 mu12)
    # A3 = G22/detG = (mu12 a^2 + mu3 b^2) wa^2/(mu3 mu12)
    # A23 = -2 G23/detG = -2 b c wa^2/mu12
    C2 = mu12 * a * a + mu3 * c * c
    C3 = mu12 * a * a + mu3 * b * b
    A2 = C2 * wa * wa / (mu3 * mu12)
    A3 = C3 * wa * wa / (mu3 * mu12)
    A23 = -2 * b * c * wa * wa / mu12
    dA2_da = (2 * mu12 * a * wa * wa - 2 * C2 * wa * wa * wa) / (mu3 * mu12)
    dA2_db = 0 * a
    dA2_dc = 2 * mu3 * c * wa * wa / (mu3 * mu12)
    dA3_da = (2 * mu12 * a * wa * wa - 2 * C3 * wa * wa * wa) / (mu3 * mu12)
    dA3_db = 2 * mu3 * b * wa * wa / (mu3 * mu12)
    dA3_dc = 0 * a
    dA23_da = 4 * b * c * wa * wa * wa / mu12
    dA23_db = -2 * c * wa * wa / mu12
    dA23_dc = -2 * b * wa * wa / mu12
    dpi2 = [mu3 * c * du3_da, mu3 * c * du3_db, u3 * mu3 + mu3 * c * du3_dc]
    dpi3 = [-mu3 * b * du3_da, -u3 * mu3 - mu3 * b * du3_db, -mu3 * b * du3_dc]
    dH2 = []
    for k in range(3):
        dA2, dA3, dA23, dp2, dp3 = [(dA2_da, dA2_db, dA2_dc)[k], (dA3_da, dA3_db, dA3_dc)[k],
                                    (dA23_da, dA23_db, dA23_dc)[k], dpi2[k], dpi3[k]]
        val = (dA2 * pi2 * pi2 + 2 * A2 * pi2 * dp2
               + dA3 * pi3 * pi3 + 2 * A3 * pi3 * dp3
               + dA23 * pi2 * pi3 + A23 * dp2 * pi3 + A23 * pi2 * dp3) / 2
        dH2.append(val)
    # dU/dq: U = m1m2/a + m1m3/d13 + m2m3/d23
    m1m2 = m.m1 * m.m2
    m1m3 = m.m1 * m.m3
    m2m3 = m.m2 * m.m3
    # dU/da = -m1m2/a^2 - m1m3 c13(c13 a - b)/d13^3 - m2m3 c23(c23 a + b)/d23^3
    g13_3 = g13 * g13 * g13
    g23_3 = g23 * g23 * g23
    dU_da = -m1m2 * wa * wa - m1m3 * c13 * (c13 * a - b) * g13_3 - m2m3 * c23 * (c23 * a + b) * g23_3
    dU_db = m1m3 * (c13 * a - b) * g13_3 - m2m3 * (c23 * a + b) * g23_3
    dU_dc = -c * (m1m3 * g13_3 + m2m3 * g23_3)
    pd1 = -gH1_a - dH2[0] + dU_da
    pd2 = -gH1_b - dH2[1] + dU_db
    pd3 = -gH1_c - dH2[2] + dU_dc
    # omega and Mdot
    om1 = u1
    om2 = u2
    om3 = u3 - ((-mu3 * c) * qd2 + (mu3 * b) * qd3) * wI
    Md0 = M1 * om3 - M2 * om2
    Md1 = M2 * om1 - M0 * om3
    Md2 = M0 * om2 - M1 * om1
    zdot = Md0 * f3[0] + Md1 * f3[1] + Md2 * f3[2]
    ephi0 = cs * f2[0] - sn * f1[0]
    ephi1 = cs * f2[1] - sn * f1[1]
    ephi2 = cs * f2[2] - sn * f1[2]
    phidot = (Md0 * ephi0 + Md1 * ephi1 + Md2 * ephi2) * wr
    # derivatives of the auxiliary variables
    wa_d = -qd1 * wa * wa
    wc_d = -qd3 * wc * wc
    I33_d = 2 * mu12 * a * qd1 + 2 * mu3 * (b * qd2 + c * qd3)
    wI_d = -I33_d * wI * wI
    s13_d = 2 * (c13 * a - b) * (c13 * qd1 - qd2) + 2 * c * qd3
    s23_d = 2 * (c23 * a + b) * (c23 * qd1 + qd2) + 2 * c * qd3
    g13_d = -s13_d * g13_3 / 2
    g23_d = -s23_d * g23_3 / 2
    r_d = -z * zdot * wr
    wr_d = z * zdot * wr * wr * wr
    sn_d = cs * phidot
    cs_d = -sn * phidot
    return [qd1, qd2, qd3, pd1, pd2, pd3, zdot, phidot,
            wa_d, wc_d, wI_d, g13_d, g23_d, r_d, wr_d, sn_d, cs_d]


# ---------------------------------------------------------------- direct fast field
def _inv(a):
    p = getattr(a, "power", None)
    if p is not None:
        return p(-1)
    return 1 / a


def _pow_m32(a):
    p = getattr(a, "power", None)
    if p is not None:
        return p(-1.5)
    return 1 / (a * _sqrt(a))


def _pow_m12(a):
    p = getattr(a, "power", None)
    if p is not None:
        return p(-0.5)
    return 1 / _sqrt(a)


def vecfield8_direct(y, fr):
    """Same field as vecfield8 but written for minimal Multi arithmetic
    (explicit reciprocals/powers, no Dual AD)."""
    a, b, c, pa, pb, pc, z, ph = y
    m = fr.m
    mu12, mu3, c13, c23 = m.mu12, m.mu3, m.c13, m.c23
    f1, f2, f3 = fr.f1, fr.f2, fr.f3
    # sphere frame: r, sin, cos
    r = _sqrt(fr.mu * fr.mu - z * z)
    co = _cos(ph)
    si = _sin(ph)
    M0 = r * (co * f1[0] + si * f2[0]) + z * f3[0]
    M1 = r * (co * f1[1] + si * f2[1]) + z * f3[1]
    M2 = r * (co * f1[2] + si * f2[2]) + z * f3[2]
    a2 = a * a
    b2 = b * b
    c2 = c * c
    bc = b * c
    I33 = mu12 * a2 + mu3 * (b2 + c2)
    iI = _inv(I33)
    ia = _inv(a)
    ic = _inv(c)
    ia2 = ia * ia
    ic2 = ic * ic
    ib = _inv(b + b)  # not used
    u3 = M2 * iI
    K1 = ia2 * ic2 / (mu12 * mu3)
    u1 = ((mu12 * a2 + mu3 * b2) * M0 + (mu3 * bc) * M1) * K1
    K2 = ia2 * ic / mu12
    u2 = (b * M0 + c * M1) * K2
    pi1 = pa
    pi2 = pb + (mu3 * c) * u3
    pi3 = pc - (mu3 * b) * u3
    qd1 = pi1 / mu12
    A2 = (mu12 * a2 + mu3 * c2) * ia2 / (mu3 * mu12)
    A3 = (mu12 * a2 + mu3 * b2) * ia2 / (mu3 * mu12)
    A23 = (-2 * bc) * ia2 / mu12
    qd2 = A2 * pi2 + A23 * pi3 / 2
    qd3 = A23 * pi2 / 2 + A3 * pi3
    # pd
    K = M2 - b * pc + c * pb
    S1 = M0 * b + M1 * c
    K2s = K * K
    S1s = S1 * S1
    ic2m = ic2 / (mu12)
    dHa = -(S1s + c2 * K2s) * (ia2 * ia) * ic2 / mu12
    dHb = (M0 * S1 - (c2 * pc) * K) * ia2 * ic2 / mu12
    ia2_ic3 = ia2 * ic2 * ic
    dHc = -(mu12 * a2 * (M0 * M0) + (mu3 * M0 * b) * S1 - (mu3 * c2 * c) * pb * K) * ia2_ic3 / (mu12 * mu3)
    s13 = (c13 * a - b) * (c13 * a - b) + c2
    s23 = (c23 * a + b) * (c23 * a + b) + c2
    g13_3 = _pow_m32(s13)
    g23_3 = _pow_m32(s23)
    m1m2, m1m3, m2m3 = m.m1 * m.m2, m.m1 * m.m3, m.m2 * m.m3
    Ua = -m1m2 * ia2 - (m1m3 * c13) * (c13 * a - b) * g13_3 - (m2m3 * c23) * (c23 * a + b) * g23_3
    Ub = (m1m3 * (c13 * a - b)) * g13_3 - (m2m3 * (c23 * a + b)) * g23_3
    Uc = -c * (m1m3 * g13_3 + m2m3 * g23_3)
    pd1 = -dHa + Ua
    pd2 = -dHb + Ub
    pd3 = -dHc + Uc
    om1 = u1
    om2 = u2
    om3 = u3 - ((-mu3 * c) * qd2 + (mu3 * b) * qd3) * iI
    Md0 = M1 * om3 - M2 * om2
    Md1 = M2 * om1 - M0 * om3
    Md2 = M0 * om2 - M1 * om1
    zdot = Md0 * f3[0] + Md1 * f3[1] + Md2 * f3[2]
    ephi0 = co * f2[0] - si * f1[0]
    ephi1 = co * f2[1] - si * f1[1]
    ephi2 = co * f2[2] - si * f1[2]
    phidot = (Md0 * ephi0 + Md1 * ephi1 + Md2 * ephi2) * _inv(r)
    return [qd1, qd2, qd3, pd1, pd2, pd3, zdot, phidot]
