"""SO(3) reduction of the spatial (3D) three-body problem at fixed nonzero
angular momentum  mu = |L| != 0  ->  8-dimensional symplectic leaf (4 DOF).

Chart (singularity-free for non-collinear, non-degenerate shapes; no Euler
angle / sphere poles appear in the Poisson formulation):

    shape  q = (a, b, c)  :=  a = |x|,  b = x.y / a,  c = |y - (x.y/a^2) x|
    with x = r1 - r2,  y = r3 - (m1 r1 + m2 r2)/(m1+m2)   (COM-free Jacobi coords)

    body frame R = [e1 e2 e3]:  e1 = x/a, e2 = (y - b e1)/c, e3 = e1 x e2
    body components:  x = R (a,0,0),  y = R (b,c,0)

The reduced phase space is the 8D leaf |M| = mu of the 9D Poisson space
(q, p, M) with brackets {q_i,p_j} = delta_ij, {M_i,M_j} = -eps_ijk M_k,
{M_i, q_j} = {M_i, p_j} = 0.  The Hamiltonian is

    H(q,p,M) = 1/2 M^T I(q)^-1 M + 1/2 (p - beta(q) u3)^T G(q)^-1 (p - beta(q) u3) - U(q)
    u = I^-1 M, u3 = u_3,  G = diag(mu12,mu3,mu3) - alpha beta beta^T, alpha = (I^-1)_33
    beta(q) = (0, -mu3 c, mu3 b)

with  mu12 = m1 m2/(m1+m2), mu3 = m3(m1+m2)/M, M = m1+m2+m3, and

    I(q) = [[mu3 c^2,        -mu3 b c,          0          ],
            [-mu3 b c,       mu12 a^2+mu3 b^2,  0          ],
            [0,              0,                 mu12 a^2+mu3(b^2+c^2)]]

    U(q) = m1 m2 / a + m1 m3 / d13 + m2 m3 / d23
    d13 = sqrt((m2/(m1+m2) a - b)^2 + c^2),  d23 = sqrt((m1/(m1+m2) a + b)^2 + c^2)

(The kinetic energy in body variables is  T = 1/2 omega^T I omega +
omega^T B qdot + 1/2 qdot^T g qdot  with B = e3 beta^T, g = diag(mu12,mu3,mu3),
M = I omega + B qdot,  p = B^T omega + g qdot.)

Vector field:  qdot = dH/dp,  pdot = -dH/dq,  Mdot = M x (dH/dM).

For local 8D symplectic charts we use the sphere chart of M around an axis
f3:  M = sqrt(mu^2 - Z^2) (cos(phi) f1 + sin(phi) f2) + Z f3,
which is canonical: {Z, phi} = 1.
"""
from __future__ import annotations

import numpy as np

# --------------------------------------------------------------------------- #
# masses / chart constants
# --------------------------------------------------------------------------- #


class Masses:
    def __init__(self, m1=1.0, m2=1.0, m3=1.0):
        self.m1, self.m2, self.m3 = m1, m2, m3
        self.M = m1 + m2 + m3
        self.mu12 = m1 * m2 / (m1 + m2)
        self.mu3 = m3 * (m1 + m2) / self.M
        self.g = np.array([self.mu12, self.mu3, self.mu3])
        self.c13 = m2 / (m1 + m2)
        self.c23 = m1 / (m1 + m2)

    def __repr__(self):
        return f"Masses({self.m1},{self.m2},{self.m3})"


M111 = Masses(1.0, 1.0, 1.0)


# --------------------------------------------------------------------------- #
# Jacobi <-> Cartesian (COM-free)
# --------------------------------------------------------------------------- #


def jacobi_from_cart(r, v, m: Masses = M111):
    r = np.asarray(r, float)
    v = np.asarray(v, float)
    x = r[0] - r[1]
    y = r[2] - (m.m1 * r[0] + m.m2 * r[1]) / (m.m1 + m.m2)
    xd = v[0] - v[1]
    yd = v[2] - (m.m1 * v[0] + m.m2 * v[1]) / (m.m1 + m.m2)
    return x, y, xd, yd


def cart_from_jacobi(x, y, m: Masses = M111):
    r = np.array([
        (m.m2 / (m.m1 + m.m2)) * x - (m.m3 / m.M) * y,
        -(m.m1 / (m.m1 + m.m2)) * x - (m.m3 / m.M) * y,
        ((m.m1 + m.m2) / m.M) * y,
    ])
    return r


def jacobi_rhs(x, y, xd, yd, m: Masses = M111):
    """12D Jacobi vector field (3D vectors)."""
    d13 = (m.m2 / (m.m1 + m.m2)) * x - y
    d23 = -(m.m1 / (m.m1 + m.m2)) * x - y
    n1 = np.dot(x, x) ** -1.5
    n13 = np.dot(d13, d13) ** -1.5
    n23 = np.dot(d23, d23) ** -1.5
    xdd = -(m.m1 + m.m2) * n1 * x - m.m3 * n13 * d13 + m.m3 * n23 * d23
    ydd = (m.M / (m.m1 + m.m2)) * (m.m1 * n13 * d13 + m.m2 * n23 * d23)
    return xd, yd, xdd, ydd


# --------------------------------------------------------------------------- #
# shape-attached frame
# --------------------------------------------------------------------------- #


def frame_from_xy(x, y):
    """Return (a,b,c,e1,e2,e3): QR frame e1 = x/|x|, e2 perp in span(x,y)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    a = np.linalg.norm(x)
    e1 = x / a
    b = np.dot(x, y) / a
    yp = y - b * e1
    c = np.linalg.norm(yp)
    e2 = yp / c
    e3 = np.cross(e1, e2)
    return a, b, c, e1, e2, e3


def chart_from_cartesian(r, v, m: Masses = M111):
    """Cartesian (COM-free or not; Jacobi removes COM) -> q, p, M, R."""
    x, y, xd, yd = jacobi_from_cart(r, v, m)
    a, b, c, e1, e2, e3 = frame_from_xy(x, y)
    R = np.column_stack([e1, e2, e3])
    u = R.T @ xd
    w = R.T @ yd
    q = np.array([a, b, c])
    p = np.array([m.mu12 * u[0], m.mu3 * w[0], m.mu3 * w[1]])
    M = np.array([
        m.mu3 * c * w[2],
        -m.mu12 * a * u[2] - m.mu3 * b * w[2],
        m.mu12 * a * u[1] + m.mu3 * (b * w[1] - c * w[0]),
    ])
    return q, p, M, R


def cartesian_from_chart(q, p, M, R, m: Masses = M111):
    """(q,p,M,R) -> r, v (COM-free; R maps body frame to space)."""
    a, b, c = q
    I = inertia(q, m)
    beta = beta_vec(q, m)
    G = shape_metric(q, m)
    u = np.linalg.solve(I, M)
    u3 = u[2]
    pi = p - beta * u3
    qd = np.linalg.solve(G, pi)
    omega = u - np.linalg.solve(I, np.array([0.0, 0.0, beta @ qd]))
    xb = np.array([a, 0.0, 0.0])
    yb = np.array([b, c, 0.0])
    xdb = np.array([qd[0], 0.0, 0.0]) + np.cross(omega, xb)
    ydb = np.array([qd[1], qd[2], 0.0]) + np.cross(omega, yb)
    x = R @ xb
    y = R @ yb
    xd = R @ xdb
    yd = R @ ydb
    r = cart_from_jacobi(x, y, m)
    v = np.array([
        (m.m2 / (m.m1 + m.m2)) * xd - (m.m3 / m.M) * yd,
        -(m.m1 / (m.m1 + m.m2)) * xd - (m.m3 / m.M) * yd,
        ((m.m1 + m.m2) / m.M) * yd,
    ])
    return r, v


# --------------------------------------------------------------------------- #
# reduced Hamiltonian pieces
# --------------------------------------------------------------------------- #


def inertia(q, m: Masses = M111):
    a, b, c = q
    mu12, mu3 = m.mu12, m.mu3
    return np.array([
        [mu3 * c * c, -mu3 * b * c, 0.0],
        [-mu3 * b * c, mu12 * a * a + mu3 * b * b, 0.0],
        [0.0, 0.0, mu12 * a * a + mu3 * (b * b + c * c)],
    ])


def beta_vec(q, m: Masses = M111):
    a, b, c = q
    return np.array([0.0, -m.mu3 * c, m.mu3 * b])


def shape_metric(q, m: Masses = M111):
    beta = beta_vec(q, m)
    I = inertia(q, m)
    alpha = np.linalg.inv(I)[2, 2]
    return np.diag(m.g) - alpha * np.outer(beta, beta)


def potential(q, m: Masses = M111):
    a, b, c = q
    r12 = a
    d13 = np.sqrt((m.m2 / (m.m1 + m.m2) * a - b) ** 2 + c * c)
    d23 = np.sqrt((m.m1 / (m.m1 + m.m2) * a + b) ** 2 + c * c)
    return m.m1 * m.m2 / r12 + m.m1 * m.m3 / d13 + m.m2 * m.m3 / d23


def hamiltonian(q, p, M, m: Masses = M111):
    I = inertia(q, m)
    beta = beta_vec(q, m)
    G = shape_metric(q, m)
    u = np.linalg.solve(I, M)
    pi = p - beta * u[2]
    return 0.5 * M @ u + 0.5 * pi @ np.linalg.solve(G, pi) - potential(q, m)


def omega_of(q, M, m: Masses = M111):
    """dH/dM = body angular velocity."""
    I = inertia(q, m)
    return np.linalg.solve(I, M)


def _dHdq_complexstep(q, p, M, m=M111, h=1e-30):
    q = np.asarray(q, float)
    grad = np.zeros(3)
    for i in range(3):
        qc = q.astype(complex)
        qc[i] += 1j * h
        # all pieces built from analytic operations: evaluate H in complex
        grad[i] = _hamiltonian_complex(qc, p, M, m).imag / h
    return grad


def _hamiltonian_complex(q, p, M, m: Masses):
    a, b, c = q
    mu12, mu3 = m.mu12, m.mu3
    I = np.array([
        [mu3 * c * c, -mu3 * b * c, 0.0],
        [-mu3 * b * c, mu12 * a * a + mu3 * b * b, 0.0],
        [0.0, 0.0, mu12 * a * a + mu3 * (b * b + c * c)],
    ], dtype=complex)
    beta = np.array([0.0, -mu3 * c, mu3 * b], dtype=complex)
    Ii = np.linalg.inv(I)
    alpha = Ii[2, 2]
    G = np.diag(np.array(m.g, dtype=complex)) - alpha * np.outer(beta, beta)
    u = Ii @ M
    pi = p - beta * u[2]
    U = (m.m1 * m.m2 / a
         + m.m1 * m.m3 / np.sqrt((m.m2 / (m.m1 + m.m2) * a - b) ** 2 + c * c)
         + m.m2 * m.m3 / np.sqrt((m.m1 / (m.m1 + m.m2) * a + b) ** 2 + c * c))
    return 0.5 * (M @ u) + 0.5 * (pi @ np.linalg.solve(G, pi)) - U


def reduced_rhs(q, p, M, m: Masses = M111):
    """9D Poisson vector field of (q,p,M)."""
    I = inertia(q, m)
    beta = beta_vec(q, m)
    G = shape_metric(q, m)
    u = np.linalg.solve(I, M)
    pi = p - beta * u[2]
    qd = np.linalg.solve(G, pi)
    pd = -_dHdq_complexstep(q, p, M, m)
    om = np.linalg.solve(I, M - np.array([0.0, 0.0, beta @ qd]))
    Md = np.cross(M, om)
    return qd, pd, Md, om


def rhs9(y, m: Masses = M111):
    q, p, M = y[:3], y[3:6], y[6:9]
    qd, pd, Md, om = reduced_rhs(q, p, M, m)
    return np.concatenate([qd, pd, Md])


def energy_cartesian(r, v, m: Masses = M111):
    r = np.asarray(r, float)
    v = np.asarray(v, float)
    T = 0.5 * (m.m1 * v[0] @ v[0] + m.m2 * v[1] @ v[1] + m.m3 * v[2] @ v[2])
    U = (m.m1 * m.m2 / np.linalg.norm(r[0] - r[1])
         + m.m1 * m.m3 / np.linalg.norm(r[0] - r[2])
         + m.m2 * m.m3 / np.linalg.norm(r[1] - r[2]))
    return T - U


def angular_momentum_cartesian(r, v, m: Masses = M111):
    r = np.asarray(r, float)
    v = np.asarray(v, float)
    return sum(mk * np.cross(rk, vk) for mk, rk, vk in zip((m.m1, m.m2, m.m3), r, v))


# --------------------------------------------------------------------------- #
# sphere chart  (Z, phi)  on |M| = mu
# --------------------------------------------------------------------------- #


def sphere_frame(f3):
    """Orthonormal (f1,f2,f3) with given f3 (unit)."""
    f3 = np.asarray(f3, float)
    f3 = f3 / np.linalg.norm(f3)
    t = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(t, f3)) > 0.9:
        t = np.array([0.0, 1.0, 0.0])
    f1 = t - np.dot(t, f3) * f3
    f1 /= np.linalg.norm(f1)
    f2 = np.cross(f3, f1)
    return np.column_stack([f1, f2, f3])


def M_from_sphere(Z, phi, mu, frame):
    f1, f2, f3 = frame[:, 0], frame[:, 1], frame[:, 2]
    r = np.sqrt(max(mu * mu - Z * Z, 0.0))
    return r * (np.cos(phi) * f1 + np.sin(phi) * f2) + Z * f3


def sphere_from_M(M, frame):
    f1, f2, f3 = frame[:, 0], frame[:, 1], frame[:, 2]
    Z = float(M @ f3)
    phi = float(np.arctan2(M @ f2, M @ f1))
    return Z, phi
