"""Time-Taylor integrator for the 12D Jacobi three-body system in 3D
(general masses, default 1,1,1).

State: x, y (3-vectors), xd, yd   with
   x = r1 - r2,  y = r3 - (m1 r1 + m2 r2)/(m1+m2)        (translation invariant)
   x'' = -(m1+m2) x/|x|^3 - m3 d13/|d13|^3 + m3 d23/|d23|^3
   y'' =  M/(m1+m2) [ m1 d13/|d13|^3 + m2 d23/|d23|^3 ]
   d13 = (m2/(m1+m2)) x - y,  d23 = -(m1/(m1+m2)) x - y,   M = m1+m2+m3

The coefficient arithmetic is duck-typed: flint arb / acb scalars, or the
truncated polynomial-ring elements RElem (ring6d) -- in which case the Taylor
step is the spatial jet in the ring variables.

Taylor coefficient recurrence (same structure as the planar pipeline Series):
with y(t) = sum_n c_n t^n,  c_{n+1} = [F(y)]_n/(n+1).
"""
from __future__ import annotations


def _sqrt(a):
    m = getattr(a, "sqrt", None)
    if m is not None:
        return m()
    return type(a)(a.ctx, a.ctx.sqrt(a.v))


def muln(a, b, n):
    s = a[0] * b[n]
    for k in range(1, n + 1):
        s = s + a[k] * b[n - k]
    return s


def sqrn(a, n):
    if n == 0:
        return a[0] * a[0]
    s = a[0] * a[n]
    s = s + s
    if n % 2 == 0:
        s = s + a[n // 2] * a[n // 2]
    for k in range(1, (n + 1) // 2):
        s = s + (a[k] * a[n - k]) * 2
    return s


def _inv3h_extend(s, w, n):
    """append coefficient n of w = s^{-3/2} (w' s = -(3/2) w s')."""
    s0 = s[0]
    if n == 0:
        w.append(1 / (s0 * _sqrt(s0)))
        return
    t1 = w[0] * (s[n] * n)
    for k in range(1, n):
        t1 = t1 + w[k] * (s[n - k] * (n - k))
    if n >= 2:
        t2 = w[1] * s[n - 1]
        for k in range(1, n - 1):
            t2 = t2 + (w[k + 1] * (k + 1)) * s[n - 1 - k]
        num = t1 * (-3) / 2 - t2
    else:
        num = t1 * (-3) / 2
    w.append(num / (n * s0))


class TaylorStep:
    """Taylor coefficients of one step from a 12D Jacobi state."""

    def __init__(self, y0, N, m=(1.0, 1.0, 1.0)):
        self.N = N
        z0 = y0[0] * 0
        self.m1 = z0 + m[0]
        self.m2 = z0 + m[1]
        self.m3 = z0 + m[2]
        self.M = self.m1 + self.m2 + self.m3
        c13 = self.m2 / (self.m1 + self.m2)
        c23 = self.m1 / (self.m1 + self.m2)
        # x,y,xd,yd: lists of 3 coefficient lists
        x = [[y0[i]] for i in range(3)]
        y = [[y0[3 + i]] for i in range(3)]
        xd = [[y0[6 + i]] for i in range(3)]
        yd = [[y0[9 + i]] for i in range(3)]
        r2, s13, s23 = [], [], []
        n1, n13, n23 = [], [], []
        d13 = [[], [], []]
        d23 = [[], [], []]
        yfac = self.M / (self.m1 + self.m2)
        for n in range(N - 1):
            for i in range(3):
                d13[i].append(c13 * x[i][n] - y[i][n])
                d23[i].append(-c23 * x[i][n] - y[i][n])
            r2.append(sum(sqrn(x[i], n) for i in range(3)))
            s13.append(sum(sqrn(d13[i], n) for i in range(3)))
            s23.append(sum(sqrn(d23[i], n) for i in range(3)))
            _inv3h_extend(r2, n1, n)
            _inv3h_extend(s13, n13, n)
            _inv3h_extend(s23, n23, n)
            a1 = [muln(n1, x[i], n) for i in range(3)]
            a13 = [muln(n13, d13[i], n) for i in range(3)]
            a23 = [muln(n23, d23[i], n) for i in range(3)]
            k = n + 1
            for i in range(3):
                xdd = -(self.m1 + self.m2) * a1[i] - self.m3 * a13[i] + self.m3 * a23[i]
                ydd = yfac * (self.m1 * a13[i] + self.m2 * a23[i])
                x[i].append(xd[i][n] / k)
                y[i].append(yd[i][n] / k)
                xd[i].append(xdd / k)
                yd[i].append(ydd / k)
        self.coef = x + y + xd + yd          # 12 lists of length N

    def last(self):
        return [c[self.N - 1] for c in self.coef]

    def coef_comp(self, k):
        """max |coefficient k| over the 12 components (upper bound helper)."""
        return max((abs(c[k]) for c in self.coef), key=_ub)

    def eval(self, h, deriv=0, order=None):
        m = self.N if order is None else order
        out = []
        for c in self.coef:
            if deriv == 0:
                acc = c[m - 1]
                for n in range(m - 2, -1, -1):
                    acc = acc * h + c[n]
            else:
                acc = c[m - 1] * (m - 1)
                for n in range(m - 2, 0, -1):
                    acc = acc * h + c[n] * n
            out.append(acc)
        return out


def _ub(a):
    """scalar upper bound of |a| (arb / acb / ring elem)."""
    f = getattr(a, "abs_upper", None)
    if f is not None:
        return f()
    if hasattr(a, "ctx"):
        return a.ctx.bound(a.v, 1)
    return abs(a)
