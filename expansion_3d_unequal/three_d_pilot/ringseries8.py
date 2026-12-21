"""Time-Taylor series of the 8D chart field over a generic coefficient algebra
(used for the implicit event re-expansion in the R6 ring, order 4).

`TCoef` is a truncated time series (list of coefficients, any algebra with
+, -, *, pow/inv/sqrt/sin/cos) supporting the operations used by
chart8d.vecfield8_direct.
"""
from __future__ import annotations

import chart8d as C8
from chart8d import _sqrt, _sin, _cos


class TCoef:
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = list(c)

    def __len__(self):
        return len(self.c)

    def _z(self):
        return self.c[0] * 0

    def __add__(self, o):
        if isinstance(o, TCoef):
            n = max(len(self.c), len(o.c))
            z = self._z()
            return TCoef([(self.c[i] if i < len(self.c) else z) + (o.c[i] if i < len(o.c) else z)
                          for i in range(n)])
        out = list(self.c)
        out[0] = out[0] + o
        return TCoef(out)

    __radd__ = __add__

    def __neg__(self):
        return TCoef([-x for x in self.c])

    def __sub__(self, o):
        if isinstance(o, TCoef):
            return self + (-o)
        out = list(self.c)
        out[0] = out[0] - o
        return TCoef(out)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, TCoef):
            n = len(self.c) + len(o.c) - 1
            out = [self.c[0] * 0 for _ in range(n)]
            for i, a in enumerate(self.c):
                for j, b in enumerate(o.c):
                    out[i + j] = out[i + j] + a * b
            return TCoef(out)
        return TCoef([x * o for x in self.c])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, TCoef):
            return self * o.power(-1)
        return TCoef([x / o for x in self.c])

    def __rtruediv__(self, o):
        return self.power(-1) * o

    def power(self, k):
        a = self.c
        n = len(a)
        c0 = a[0]
        if k == -1:
            i0 = _inv(c0)
            u0 = i0
        elif k == 0.5:
            u0 = _sqrt(c0)
        elif k == -0.5:
            u0 = _inv(_sqrt(c0))
        elif k == -1.5:
            u0 = _m32(c0)
        else:
            raise ValueError(k)
        u = [u0]
        i0 = _inv(c0)
        for m in range(1, n):
            acc = a[0] * 0
            for j in range(1, m + 1):
                acc = acc + a[j] * u[m - j] * (0 if False else ((k + 1) * j - m))
            u.append(acc * i0 / m)
        return TCoef(u)

    def inv(self):
        return self.power(-1)

    def sqrt(self):
        return self.power(0.5)

    def sin(self):
        a = self.c
        n = len(a)
        s = [_sin(a[0])]
        c = [_cos(a[0])]
        for m in range(1, n):
            acc = a[0] * 0
            acc2 = a[0] * 0
            for k in range(1, m + 1):
                acc = acc + a[k] * c[m - k] * k
                acc2 = acc2 - a[k] * s[m - k] * k
            s.append(acc / m)
            c.append(acc2 / m)
        return TCoef(s)

    def cos(self):
        a = self.c
        n = len(a)
        s = [_sin(a[0])]
        c = [_cos(a[0])]
        for m in range(1, n):
            acc = a[0] * 0
            acc2 = a[0] * 0
            for k in range(1, m + 1):
                acc = acc + a[k] * c[m - k] * k
                acc2 = acc2 - a[k] * s[m - k] * k
            s.append(acc / m)
            c.append(acc2 / m)
        return TCoef(c)


def _inv(x):
    if hasattr(x, "ctx") and hasattr(x, "v"):
        ctx = x.ctx
        return type(x)(ctx, ctx.inv(x.v))
    return 1 / x


def _m32(x):
    if hasattr(x, "ctx") and hasattr(x, "v"):
        ctx = x.ctx
        return type(x)(ctx, ctx.inv3h(x.v))
    return 1 / (x * _sqrt(x))


def taylor_chart8(y0, fr, N):
    """Time-Taylor coefficients c[i][n], n=0..N-1, of the 8D chart solution
    through y0 (list of 8 coefficients in the working algebra)."""
    cs = [[y0[i]] for i in range(8)]
    for n in range(N - 1):
        ys = [TCoef(cs[i]) for i in range(8)]
        F = C8.vecfield8_direct(ys, fr)
        for i in range(8):
            fc = F[i].c
            coeff = fc[n] if n < len(fc) else cs[i][0] * 0
            cs[i].append(coeff / (n + 1))
    return cs


def evaluate_ring(cs, tau):
    """Horner evaluate the time series cs[i] (list of coefficients) at tau."""
    out = []
    for c in cs:
        acc = c[-1]
        for n in range(len(c) - 2, -1, -1):
            acc = acc * tau + c[n]
        out.append(acc)
    return out
