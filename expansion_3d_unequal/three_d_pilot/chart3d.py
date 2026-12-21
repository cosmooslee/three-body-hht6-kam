"""Generic (duck-typed) implementation of the SO(3)-reduced 3D three-body chart
q=(a,b,c), p=(pa,pb,pc), M=(M1,M2,M3), usable with float, mpmath, flint arb/acb
and the truncated polynomial ring RElem (ring6d).

Closed forms used (see reduced3d.py for the derivation):

  I^{-1} M:  det = mu12 mu3 a^2 c^2
     u1 = ((mu12 a^2 + mu3 b^2) M1 + mu3 b c M2)/det
     u2 = (mu3 b c M1 + mu3 c^2 M2)/det      [= (b M1 + c M2)/(mu12 a^2 c)]
     u3 = M3 / I33,   I33 = mu12 a^2 + mu3(b^2+c^2)
  beta = (0, -mu3 c, mu3 b),   pi = p - beta u3
  G = diag(mu12, mu3(1 - mu3 c^2/I33), mu3(1 - mu3 b^2/I33))   (diagonal!)
  H = 1/2 M.u + 1/2 (pi1^2/mu12 + pi2^2/G2 + pi3^2/G3) - U(q)
  U = m1 m2/a + m1 m3/d13 + m2 m3/d23
  d13^2 = (m2/(m1+m2) a - b)^2 + c^2,   d23^2 = (m1/(m1+m2) a + b)^2 + c^2
  qdot = G^{-1} pi,  pdot = -dH/dq,  Mdot = M x omega,
  omega = u - (0, 0, (beta.qdot)/I33)
"""
from __future__ import annotations


def _sqrt(a):
    s = getattr(a, "sqrt", None)
    if s is not None:
        return s()
    if hasattr(a, "ctx") and hasattr(a, "v"):      # RElem of a ring
        return type(a)(a.ctx, a.ctx.sqrt(a.v))
    import math
    return math.sqrt(a)


def _scale(a, c):
    return a * c


class Dual:
    """Forward-mode derivative: value v (any algebra) and gradient list g."""

    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v = v
        self.g = list(g)

    @staticmethod
    def lift(a, n):
        if isinstance(a, Dual):
            return a
        return Dual(a, [0] * n)

    def __add__(self, o):
        if isinstance(o, Dual):
            return Dual(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])
        return Dual(self.v + o, self.g[:])

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Dual):
            return Dual(self.v - o.v, [a - b for a, b in zip(self.g, o.g)])
        return Dual(self.v - o, self.g[:])

    def __rsub__(self, o):
        return Dual(o - self.v, [-a for a in self.g])

    def __neg__(self):
        return Dual(-self.v, [-a for a in self.g])

    def __mul__(self, o):
        if isinstance(o, Dual):
            return Dual(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.g, o.g)])
        return Dual(self.v * o, [a * o for a in self.g])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, Dual):
            q = self.v / o.v
            return Dual(q, [(a * o.v - self.v * b) / (o.v * o.v) for a, b in zip(self.g, o.g)])
        return Dual(self.v / o, [a / o for a in self.g])

    def __rtruediv__(self, o):
        q = o / self.v
        return Dual(q, [-o * a / (self.v * self.v) for a in self.g])

    def sqrt(self):
        s = _sqrt(self.v)
        return Dual(s, [a / (2 * s) for a in self.g])


def _dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def _cross(x, y):
    return [x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0]]


def _zero3(m):
    return (m.mu12 * 0, m.mu3 * 0, m.mu3 * 0)


class Masses:
    def __init__(self, m1=1.0, m2=1.0, m3=1.0):
        self.m1, self.m2, self.m3 = m1, m2, m3
        self.M = m1 + m2 + m3
        self.mu12 = m1 * m2 / (m1 + m2)
        self.mu3 = m3 * (m1 + m2) / self.M
        self.c13 = m2 / (m1 + m2)       # d13 = c13 x - y
        self.c23 = m1 / (m1 + m2)       # d23 = -c23 x - y


M111 = Masses(1.0, 1.0, 1.0)


def pieces(q, m=M111):
    a, b, c = q[0], q[1], q[2]
    I33 = m.mu12 * a * a + m.mu3 * (b * b + c * c)
    det = m.mu12 * m.mu3 * a * a * c * c
    al = 1 / I33
    G22 = m.mu3 - al * m.mu3 * m.mu3 * c * c
    G33 = m.mu3 - al * m.mu3 * m.mu3 * b * b
    G23 = al * m.mu3 * m.mu3 * b * c
    detG = G22 * G33 - G23 * G23
    return I33, det, G22, G33, G23, detG


def H(q, p, M, m=M111):
    a, b, c = q[0], q[1], q[2]
    I33, det, G22, G33, G23, detG = pieces(q, m)
    M1, M2, M3 = M[0], M[1], M[2]
    u1 = ((m.mu12 * a * a + m.mu3 * b * b) * M1 + m.mu3 * b * c * M2) / det
    u2 = (m.mu3 * b * c * M1 + m.mu3 * c * c * M2) / det
    u3 = M3 / I33
    beta2 = -m.mu3 * c
    beta3 = m.mu3 * b
    pi1 = p[0]
    pi2 = p[1] - beta2 * u3
    pi3 = p[2] - beta3 * u3
    h1 = (M1 * u1 + M2 * u2 + M3 * u3) / 2
    h2 = (pi1 * pi1 / m.mu12
          + (G33 * pi2 * pi2 - 2 * G23 * pi2 * pi3 + G22 * pi3 * pi3) / detG) / 2
    d13 = _sqrt((m.c13 * a - b) * (m.c13 * a - b) + c * c)
    d23 = _sqrt((m.c23 * a + b) * (m.c23 * a + b) + c * c)
    U = m.m1 * m.m2 / a + m.m1 * m.m3 / d13 + m.m2 * m.m3 / d23
    return h1 + h2 - U


def gradH_q(q, p, M, m=M111):
    n = 3
    qd = [Dual(q[i], [1 if i == j else 0 for j in range(n)]) for i in range(3)]
    out = H(qd, p, M, m)
    return out.g


def vecfield(q, p, M, m=M111):
    """Return qd, pd, Md, omega."""
    a, b, c = q[0], q[1], q[2]
    I33, det, G22, G33, G23, detG = pieces(q, m)
    M1, M2, M3 = M[0], M[1], M[2]
    u1 = ((m.mu12 * a * a + m.mu3 * b * b) * M1 + m.mu3 * b * c * M2) / det
    u2 = (m.mu3 * b * c * M1 + m.mu3 * c * c * M2) / det
    u3 = M3 / I33
    beta2 = -m.mu3 * c
    beta3 = m.mu3 * b
    pi1 = p[0]
    pi2 = p[1] - beta2 * u3
    pi3 = p[2] - beta3 * u3
    qd = [pi1 / m.mu12, (G33 * pi2 - G23 * pi3) / detG, (-G23 * pi2 + G22 * pi3) / detG]
    pd = [-g for g in gradH_q(q, p, M, m)]
    bq = beta2 * qd[1] + beta3 * qd[2]
    om = [u1, u2, u3 - bq / I33]
    Md = _cross(M, om)
    return qd, pd, Md, om


def potential(q, m=M111):
    a, b, c = q[0], q[1], q[2]
    d13 = _sqrt((m.c13 * a - b) * (m.c13 * a - b) + c * c)
    d23 = _sqrt((m.c23 * a + b) * (m.c23 * a + b) + c * c)
    return m.m1 * m.m2 / a + m.m1 * m.m3 / d13 + m.m2 * m.m3 / d23


def chart_from_jacobi(x, y, xd, yd, m=M111):
    """12D Jacobi state -> (q, p, M) with q=(a,b,c), p=(pa,pb,pc)."""
    r2 = _dot(x, x)
    a = _sqrt(r2)
    e1 = [x[i] / a for i in range(3)]
    xy = _dot(x, y)
    b = xy / a
    yp = [y[i] - b * e1[i] for i in range(3)]
    c = _sqrt(_dot(yp, yp))
    e2 = [yp[i] / c for i in range(3)]
    e3 = _cross(e1, e2)
    u = [_dot(xd, e1), _dot(xd, e2), _dot(xd, e3)]
    w = [_dot(yd, e1), _dot(yd, e2), _dot(yd, e3)]
    q = [a, b, c]
    p = [m.mu12 * u[0], m.mu3 * w[0], m.mu3 * w[1]]
    M = [m.mu3 * c * w[2],
         -m.mu12 * a * u[2] - m.mu3 * b * w[2],
         m.mu12 * a * u[1] + m.mu3 * (b * w[1] - c * w[0])]
    return q, p, M


def rv_from_jacobi(x, y, xd, yd, m=M111):
    r1 = [m.c13 * x[i] - (m.m3 / m.M) * y[i] for i in range(3)]
    r2 = [-m.c23 * x[i] - (m.m3 / m.M) * y[i] for i in range(3)]
    r3 = [((m.m1 + m.m2) / m.M) * y[i] for i in range(3)]
    v1 = [m.c13 * xd[i] - (m.m3 / m.M) * yd[i] for i in range(3)]
    v2 = [-m.c23 * xd[i] - (m.m3 / m.M) * yd[i] for i in range(3)]
    v3 = [((m.m1 + m.m2) / m.M) * yd[i] for i in range(3)]
    return (r1, r2, r3), (v1, v2, v3)


def jacobi_from_rv(r, v, m=M111):
    x = [r[0][i] - r[1][i] for i in range(3)]
    y = [r[2][i] - (m.m1 * r[0][i] + m.m2 * r[1][i]) / (m.m1 + m.m2) for i in range(3)]
    xd = [v[0][i] - v[1][i] for i in range(3)]
    yd = [v[2][i] - (m.m1 * v[0][i] + m.m2 * v[1][i]) / (m.m1 + m.m2) for i in range(3)]
    return x + y + xd + yd
