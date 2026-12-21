"""6D Poincare section chart for the 8D SO(3)-reduced chart (O9(1.0)).

Section: b = 0 (= x.y = 0), orientation bdot > 0.
Coordinates: x6 = (a, c, Z, pa, pc, phi).

  * embed8(x6)   : x6 -> 8D chart state (a, 0, c, pa, pb, pc, Z, phi) with pb
                   obtained from the energy H = E (branch +).
  * project8(y8) : 8D chart state -> x6  (exact on b = 0).
  * S6(x6)       : the reversor S6 = pi6 o S o E on the section, where
                   S = (time reversal) o R_z(pi) o (1<->2), E is the 12D
                   Jacobi embedding (section6d.Section6D.embed), S acts on
                   the 12D state by
                     (r1,r2,r3,v1,v2,v3) -> (Rz r2, Rz r1, Rz r3; -Rz v2, -Rz v1, -Rz v3).
                   Works on arb and on the R6 ring elements around x6* (phi*=0).
"""
from __future__ import annotations

import chart3d as C
import chart8d as C8
from chart8d import _sqrt, _sin, _cos


def _atan2(y, x):
    if hasattr(y, "ctx") and hasattr(y, "v"):
        t = y / x
        return t - (t * t * t) / 3
    if hasattr(y, "atan2"):
        return type(y).atan2(y, x)
    return (y / x).atan()


def embed8(x6, fr, E, branch=1):
    """x6 = (a,c,Z,pa,pc,phi) -> [a, b=0, c, pa, pb, pc, Z, phi] with H = E."""
    a, c, Z, pa, pc, phi = x6
    m = fr.m
    mu12, mu3 = m.mu12, m.mu3
    b = a * 0
    M = C8.sphere_M(Z, phi, fr)
    M0, M1, M2 = M
    I33 = mu12 * a * a + mu3 * (b * b + c * c)
    u3 = M2 / I33
    u1 = ((mu12 * a * a + mu3 * b * b) * M0 + mu3 * b * c * M1) / (mu12 * mu3 * a * a * c * c)
    u2 = (b * M0 + c * M1) / (mu12 * a * a * c)
    A2 = (mu12 * a * a + mu3 * c * c) / (mu3 * mu12 * a * a)
    s13 = (m.c13 * a - b) * (m.c13 * a - b) + c * c
    s23 = (m.c23 * a + b) * (m.c23 * a + b) + c * c
    U = m.m1 * m.m2 / a + m.m1 * m.m3 / _sqrt(s13) + m.m2 * m.m3 / _sqrt(s23)
    Ekin = (M0 * u1 + M1 * u2 + M2 * u3) / 2
    # potential terms in pi: pi1 = pa, pi2 = pb - beta2 u3, pi3 = pc - beta3 u3 = pc
    # H = Ekin + 1/2 (pa^2/mu12 + A2 pi2^2 + (1/mu3) pi3^2) - U
    Q = 2 * (E + U - Ekin) - pa * pa / mu12 - pc * pc / mu3
    pi2 = (Q / A2).sqrt() if hasattr(Q, "sqrt") else _sqrt(Q / A2)
    if branch < 0:
        pi2 = -pi2
    pb = pi2 - mu3 * c * u3
    return [a, b, c, pa, pb, pc, Z, phi]


def project8(y8):
    return [y8[0], y8[2], y8[6], y8[3], y8[5], y8[7]]


def jacobi12_from_y8(y8, fr, mu, L0, E):
    """8D chart state -> 12D Jacobi state with the minimal rotation mapping the
    body-frame M onto the fixed space-frame L0 (same convention as
    section6d.Section6D.embed)."""
    a, b, c, pa, pb, pc, Z, phi = y8
    m = fr.m
    mu12, mu3 = m.mu12, m.mu3
    q = [a, b, c]
    p = [pa, pb, pc]
    M = C8.sphere_M(Z, phi, fr)
    I33, det, G22, G33, G23, detG = C.pieces(q, m)
    M0, M1, M2 = M
    u1 = ((mu12 * a * a + mu3 * b * b) * M0 + mu3 * b * c * M1) / det
    u2 = (mu3 * b * c * M0 + mu3 * c * c * M1) / det
    u3 = M2 / I33
    beta2 = -mu3 * c
    beta3 = mu3 * b
    pi1 = pa
    pi2 = pb - beta2 * u3
    pi3 = pc - beta3 * u3
    qd = [(pi1) / mu12, (G33 * pi2 - G23 * pi3) / detG, (-G23 * pi2 + G22 * pi3) / detG]
    bq = beta2 * qd[1] + beta3 * qd[2]
    om = [u1, u2, u3 - bq / I33]
    xb = [a, b, c * 0]
    yb = [b, c, c * 0]
    wx = C._cross(om, xb)
    wy = C._cross(om, yb)
    xdb = [qd[0] + wx[0], qd[1] * 0 + wx[1], wx[2]]
    ydb = [qd[1] + wy[0], qd[2] + wy[1], wy[2]]
    # minimal rotation u -> v
    u = [t / mu for t in M]
    v = [t / mu for t in L0]
    w = C._cross(u, v)
    cs = C._dot(u, v)
    wx2 = C._cross(w, w)
    den1 = 1 + cs
    R = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            hx = 0
            if (i, j) == (0, 1):
                hx = -w[2]
            elif (i, j) == (0, 2):
                hx = w[1]
            elif (i, j) == (1, 0):
                hx = w[2]
            elif (i, j) == (1, 2):
                hx = -w[0]
            elif (i, j) == (2, 0):
                hx = -w[1]
            elif (i, j) == (2, 1):
                hx = w[0]
            R[i][j] = (1 if i == j else 0) + hx
    ww = C._dot(w, w)
    for i in range(3):
        for j in range(3):
            R[i][j] = R[i][j] + (w[i] * w[j] - (ww if i == j else 0)) / den1
    x = [R[i][0] * a for i in range(3)]
    y = [R[i][1] * c for i in range(3)]
    xd = [sum(R[i][j] * xdb[j] for j in range(3)) for i in range(3)]
    yd = [sum(R[i][j] * ydb[j] for j in range(3)) for i in range(3)]
    return x + y + xd + yd


def apply_S_jacobi12(y12, fr, m):
    """S = (time reversal) o R_z(pi) o (1<->2) on the 12D Jacobi state."""
    x, y, xd, yd = y12[0:3], y12[3:6], y12[6:9], y12[9:12]
    # r/v from Jacobi (m1=m2=1, m3=1 general masses via m.c13 etc.)
    # use chart3d.rv_from_jacobi
    (r1, r2, r3), (v1, v2, v3) = C.rv_from_jacobi(x, y, xd, yd, m)
    Rz = lambda a: [-a[0], -a[1], a[2]]
    r1n = Rz(r2)
    r2n = Rz(r1)
    r3n = Rz(r3)
    v1n = [-t for t in Rz(v2)]
    v2n = [-t for t in Rz(v1)]
    v3n = [-t for t in Rz(v3)]
    return C.jacobi_from_rv((r1n, r2n, r3n), (v1n, v2n, v3n), m)


def S6(x6, fr, mu, L0, E):
    """S6 = project o S o embed on the section (identity at x6*)."""
    y8 = embed8(x6, fr, E)
    y12 = jacobi12_from_y8(y8, fr, mu, L0, E)
    ys = apply_S_jacobi12(y12, fr, fr.m)
    q, p, M = C.chart_from_jacobi(ys[0:3], ys[3:6], ys[6:9], ys[9:12], fr.m)
    Z = C._dot(M, fr.f3)
    y = C._dot(M, fr.f2)
    xx = C._dot(M, fr.f1)
    phi = _atan2(y, xx)
    return [q[0], q[2], Z, p[0], p[2], phi]
