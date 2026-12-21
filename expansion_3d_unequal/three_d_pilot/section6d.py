"""6D Poincare section chart for the SO(3)-reduced spatial three-body problem
(O9(1.0), m1=m2=m3=1).

Section: x.y = 0   (i.e. b = 0 in the shape chart), oriented crossing
(x.y)' > 0.  The periodic orbit O9 starts on it at t=0 and lands on it again
at t=T (catalogue period).

Coordinates on the section (after eliminating p_b by the energy H = E):

     x6 = (a, c, Z, pa, pc, phi)

   (a, c)   shape coords (b = 0),   (pa, pc) their momenta
   (Z, phi) canonical sphere chart of the body-frame angular momentum M:
            M = sqrt(mu^2 - Z^2) (cos(phi) f1 + sin(phi) f2) + Z f3
            {Z, phi} = 1   (canonical pair)

The embedding E: x6 -> 12D Jacobi state chooses the rotation R that maps the
body-frame M onto the fixed space-frame angular momentum L0 (minimal
rotation).  The projection pi6: 12D Jacobi state -> x6 is algebraic
(chart3d.chart_from_jacobi + atan2).  pi6 o E = id.
"""
from __future__ import annotations

import math

import chart3d as C


def _sin(a):
    if hasattr(a, "sin"):
        return a.sin()
    if hasattr(a, "ctx"):                       # truncated ring: degree <= 3
        return a - (a * a * a) / 6
    return math.sin(a)


def _cos(a):
    if hasattr(a, "cos"):
        return a.cos()
    if hasattr(a, "ctx"):
        return 1 - (a * a) / 2
    return math.cos(a)


def _atan2(y, x):
    if hasattr(y, "v") and hasattr(y, "ctx"):   # ring: atan(y/x), degree <= 3
        t = y / x
        return t - (t * t * t) / 3
    if hasattr(y, "atan2"):
        return type(y).atan2(y, x)
    return math.atan2(y, x)


def _sqrt(a):
    return C._sqrt(a)


class Section6D:
    def __init__(self, m, E_energy, L0, f3, branch=1):
        """m: Masses (constants in the working type), E_energy: arb/float,
        L0: space-frame angular momentum vector (same type), f3: unit vector
        (not parallel to M*); branch: sign of the sqrt in solving p_b."""
        self.m = m
        self.E = E_energy
        self.L0 = list(L0)
        self.mu = _sqrt(C._dot(L0, L0))
        n3 = _sqrt(C._dot(f3, f3))
        self.f3 = [a / n3 for a in f3]
        # frame (f1,f2,f3): f1 = direction of the fixed point M projected
        # to the plane perpendicular to f3 -> phi* = 0.
        self.branch = branch
        self.f1 = None
        self.f2 = None

    def set_axis_from_M(self, Mstar):
        f3 = self.f3
        m3 = C._dot(Mstar, f3)
        proj = [Mstar[i] - m3 * f3[i] for i in range(3)]
        n = _sqrt(C._dot(proj, proj))
        self.f1 = [a / n for a in proj]
        self.f2 = C._cross(f3, self.f1)
        self.Zstar = m3

    def M_of(self, Z, phi):
        r = _sqrt(self.mu * self.mu - Z * Z)
        co = _cos(phi)
        si = _sin(phi)
        return [r * (co * self.f1[i] + si * self.f2[i]) + Z * self.f3[i] for i in range(3)]

    def Zphi_of(self, M):
        Z = C._dot(M, self.f3)
        y = C._dot(M, self.f2)
        x = C._dot(M, self.f1)
        return Z, _atan2(y, x)

    # ------------------------------------------------------------------ embed
    def embed(self, x6):
        """x6 = (a,c,Z,pa,pc,phi) -> 12D Jacobi state [x,y,xd,yd]."""
        m = self.m
        a, c, Z, pa, pc, phi = x6
        b = 0 * a
        q = [a, b, c]
        M = self.M_of(Z, phi)
        I33, det, G22, G33, G23, detG = C.pieces(q, m)
        u1 = ((m.mu12 * a * a + m.mu3 * b * b) * M[0] + m.mu3 * b * c * M[1]) / det
        u2 = (m.mu3 * b * c * M[0] + m.mu3 * c * c * M[1]) / det
        u3 = M[2] / I33
        beta2 = -m.mu3 * c
        beta3 = m.mu3 * b
        d13 = _sqrt((m.c13 * a - b) * (m.c13 * a - b) + c * c)
        d23 = _sqrt((m.c23 * a + b) * (m.c23 * a + b) + c * c)
        U = m.m1 * m.m2 / a + m.m1 * m.m3 / d13 + m.m2 * m.m3 / d23
        Q = self.E + U - (M[0] * u1 + M[1] * u2 + M[2] * u3) / 2
        # z = p - beta u3 ; solve for z2 = pb - beta2 u3
        z1 = pa
        z3 = pc - beta3 * u3
        A = G33 / detG
        Bc = -2 * G23 * z3 / detG
        Cc = z1 * z1 / m.mu12 + G22 * z3 * z3 / detG - 2 * Q
        disc = Bc * Bc - 4 * A * Cc
        sq = _sqrt(disc)
        z2 = (-Bc + self.branch * sq) / (2 * A)
        pb = z2 + beta2 * u3
        p = [pa, pb, pc]
        pi1, pi2, pi3 = z1, z2, z3
        qd = [pi1 / m.mu12, (G33 * pi2 - G23 * pi3) / detG, (-G23 * pi2 + G22 * pi3) / detG]
        bq = beta2 * qd[1] + beta3 * qd[2]
        om = [u1, u2, u3 - bq / I33]
        # body-frame velocities
        xb = [a, b, c * 0]
        yb = [b, c, c * 0]
        wx = C._cross(om, xb)
        wy = C._cross(om, yb)
        xdb = [qd[0] + wx[0], qd[1] * 0 + wx[1], wx[2]]
        ydb = [qd[1] + wy[0], qd[2] + wy[1], wy[2]]
        # attitude: minimal rotation u -> v,  u = M/mu, v = L0/mu
        u = [t / self.mu for t in M]
        v = [t / self.mu for t in self.L0]
        w = C._cross(u, v)
        cs = C._dot(u, v)
        # R = I + [w]_x + [w]_x^2/(1+cs)
        wx2 = C._cross(w, w)
        den1 = 1 + cs
        R = [[0] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                e = 1 if i == j else 0
                # [w]_x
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
                R[i][j] = (1 if i == j else 0) + hx + wx2[i] * 0 + 0
        # add [w]_x^2 / (1+cs): [w]_x^2 = w w^T - (w.w) I
        ww = C._dot(w, w)
        for i in range(3):
            for j in range(3):
                R[i][j] = R[i][j] + (w[i] * w[j] - (ww if i == j else 0)) / den1
        x = [R[i][0] * a for i in range(3)]
        y = [R[i][1] * c for i in range(3)]
        xd = [sum(R[i][j] * xdb[j] for j in range(3)) for i in range(3)]
        yd = [sum(R[i][j] * ydb[j] for j in range(3)) for i in range(3)]
        return x + y + xd + yd

    # ---------------------------------------------------------------- project
    def project(self, y12):
        m = self.m
        q, p, M = C.chart_from_jacobi(y12[0:3], y12[3:6], y12[6:9], y12[9:12], m)
        Z, phi = self.Zphi_of(M)
        return [q[0], q[2], Z, p[0], p[2], phi]
