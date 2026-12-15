"""Taylor series in physical time of the reduced three-body system, built
coefficient by coefficient over a level-1 algebra (arb balls or jets).

The recurrence is the general one for an autonomous ODE y' = f(y): with
y = sum_n Y_n t^n,   Y_{n+1} = [f(Y)]_n / (n+1).
No second-order reduction is used (the system is first order in (q, p)), so the
same code builds the C0 series and the jet series.

Everything below is generic in the level-1 algebra: pass :class:`ArbL1` for a
plain ball propagation (C0), or :class:`RingL1` to get the jets.

Fast engine: when the level-1 algebra is a plain arb (or acb) ball the whole
recurrence runs in the C core ``kam._fast``, which performs exactly the same
sequence of FLINT operations without Python objects.  The Python loops remain
as the reference implementation and as a fallback.
"""
from __future__ import annotations

from flint import arb, acb, ctx

try:
    from . import _fast as _C
except Exception:                                    # pragma: no cover
    _C = None

from ._pack import pack, pack_acb


def muln(a, b, n):
    """coefficient n of the product of two series given by coefficient lists."""
    s = a[0] * b[n]
    for k in range(1, n + 1):
        s = s + a[k] * b[n - k]
    return s


def sqrn(a, n):
    """coefficient n of a*a."""
    if n == 0:
        return a[0] * a[0]
    s = a[0] * a[n]
    s = s + s
    if n % 2 == 0:
        s = s + a[n // 2] * a[n // 2]
    for k in range(1, (n + 1) // 2):
        s = s + (a[k] * a[n - k]) * 2
    return s


class Series:
    """Coefficient lists of the six components plus the intermediates."""

    COMPONENTS = ("q1", "q2", "q3", "p1", "p2", "p3")

    def __init__(self, L1, N):
        self.L1 = L1
        self.N = N
        self.Y = [[] for _ in range(6)]      # q1 q2 q3 p1 p2 p3
        self.iq1 = []      # 1/q1
        self.iq12 = []     # 1/q1^2
        self.iq13 = []     # 1/q1^3
        self.S = []        # Sigma = q2 p3 - q3 p2
        self.S2 = []       # Sigma^2
        self.r2 = []
        self.r3i = []      # (q2^2+q3^2)^(-3/2) = 1/r^3
        self.u2 = []
        self.u3i = []      # ((q1-q2)^2+q3^2)^(-3/2)
        self.d = []        # q1 - q2
        self.Sq12 = []     # Sigma / q1^2
        self.P3Q3 = []     # p3 q3
        self.SQ3 = []      # Sigma q3
        self.P3Q2 = []     # p3 q2
        self.SQ2 = []      # Sigma q2
        self.P3SQ = []     # p3^2
        self.P3P2 = []     # p3 p2

    # ------------------------------------------------------------------ build
    def build(self, y0):
        """y0: six level-1 elements.  Fills the coefficient lists (length N)."""
        if _C is not None and self._fast(y0):
            return self
        N = self.N
        Y = self.Y
        for i in range(6):
            Y[i].append(y0[i])
        for n in range(N - 1):
            self._extend(n)
            f = self._rhs_coeff(n)
            for i in range(6):
                Y[i].append(f[i] / (n + 1))
        return self

    # ------------------------------------------------------- C fast path
    def _fast(self, y0):
        """Run the recurrence in the C core when the scalar type allows it."""
        if getattr(self.L1, "name", "") != "arb" or len(y0) != 6:
            return False
        isa = all(type(y) is arb for y in y0)
        isc = all(type(y) is acb for y in y0)
        if not (isa or isc):
            return False
        N = self.N
        _C.set_prec(ctx.prec)
        if isa:
            out = _C.series_build([pack(y) for y in y0], N)
        else:
            out = _C.series_build_acb([pack_acb(y) for y in y0], N)
        self.Y = list(out["Y"])
        # only the lists the tail machinery reads are materialised; the rest of
        # the recurrence still lives in the C core
        for name in ("iq1", "r3i", "u3i"):
            setattr(self, name, out[name])
        for name in ("iq12", "iq13", "S", "S2", "r2", "u2", "d", "Sq12",
                     "P3Q3", "SQ3", "P3Q2", "SQ2", "P3SQ", "P3P2"):
            setattr(self, name, [])
        return True

    def _extend(self, n):
        """append index n of every intermediate series."""
        L1 = self.L1
        q1, q2, q3, p1, p2, p3 = self.Y
        self.d.append(q1[n] - q2[n])
        self.r2.append(sqrn(q2, n) + sqrn(q3, n))
        self.u2.append(sqrn(self.d, n) + sqrn(q3, n))
        if n == 0:
            self.iq1.append(L1.inv(q1[0]))
        else:
            s = self.iq1[0] * q1[n]
            for k in range(1, n):
                s = s + self.iq1[k] * q1[n - k]
            self.iq1.append(-s / q1[0])
        self.iq12.append(sqrn(self.iq1, n))
        if n == 0:
            self.iq13.append(self.iq12[0] * self.iq1[0])
        else:
            self.iq13.append(muln(self.iq12, self.iq1, n))
        S = muln(q2, p3, n) - muln(q3, p2, n)
        self.S.append(S)
        self.S2.append(sqrn(self.S, n))
        self.Sq12.append(muln(self.S, self.iq12, n))
        self.P3Q3.append(muln(p3, q3, n))
        self.SQ3.append(muln(self.S, q3, n))
        self.P3Q2.append(muln(p3, q2, n))
        self.SQ2.append(muln(self.S, q2, n))
        self.P3SQ.append(sqrn(p3, n))
        self.P3P2.append(muln(p3, p2, n))
        self._inv3h_extend(n, self.r2, self.r3i)
        self._inv3h_extend(n, self.u2, self.u3i)

    def _inv3h_extend(self, n, s, w):
        """append index n of w = s^(-3/2) using (w' s) = -3/2 (w s')."""
        L1 = self.L1
        s0 = s[0]
        if n == 0:
            w.append(L1.inv3h(s0))
            return
        t1 = w[0] * (s[n] * n)
        for k in range(1, n):
            t1 = t1 + w[k] * (s[n - k] * (n - k))
        if n >= 2:
            t2 = w[1] * s[n - 1]
            for k in range(1, n - 1):
                t2 = t2 + (w[k + 1] * (k + 1)) * s[n - 1 - k]
            num = t1 * (-1.5) - t2
        else:
            num = t1 * (-1.5)
        w.append(num / (n * s0))

    def _rhs_coeff(self, n):
        q1, q2, q3, p1, p2, p3 = self.Y
        iq1, iq12, iq13 = self.iq1, self.iq12, self.iq13
        S, S2, Sq12 = self.S, self.S2, self.Sq12
        r3i, u3i, d = self.r3i, self.u3i, self.d
        # q1' = 2 p1 + p2
        f0 = 2 * p1[n] + p2[n]
        # q2' = 2 p2 + p1 + p3 q3/q1 - 2 Sigma q3/q1^2
        f1 = (2 * p2[n] + p1[n]
              + muln(self.P3Q3, iq1, n) - 2 * muln(self.SQ3, iq12, n))
        # q3' = 2 p3 - Sigma/q1 - p3 q2/q1 + 2 Sigma q2/q1^2
        f2 = (2 * p3[n] - muln(S, iq1, n) - muln(self.P3Q2, iq1, n)
              + 2 * muln(self.SQ2, iq12, n))
        # p1' = -p3 Sigma/q1^2 + 2 Sigma^2/q1^3 - 1/q1^2 - (q1-q2)/u^3
        f3 = (-muln(Sq12, p3, n) + 2 * muln(S2, iq13, n)
              - iq12[n] - muln(d, u3i, n))
        # p2' = p3^2/q1 - 2 Sigma p3/q1^2 - q2/r^3 + (q1-q2)/u^3
        f4 = (muln(self.P3SQ, iq1, n) - 2 * muln(Sq12, p3, n)
              - muln(q2, r3i, n) + muln(d, u3i, n))
        # p3' = -p3 p2/q1 + 2 Sigma p2/q1^2 - q3/r^3 - q3/u^3
        f5 = (-muln(self.P3P2, iq1, n) + 2 * muln(Sq12, p2, n)
              - muln(q3, r3i, n) - muln(q3, u3i, n))
        return [f0, f1, f2, f3, f4, f5]


def evaluate(series, h, order=None):
    """Horner evaluation of the polynomial part at t = h (an arb or an
    interval).  Returns six level-1 elements."""
    N = series.N if order is None else order
    out = []
    for comp in series.Y:
        acc = comp[N - 1]
        for n in range(N - 2, -1, -1):
            acc = acc * h + comp[n]
        out.append(acc)
    return out


def evaluate_derivative(series, h, order=None):
    """p'(h) as an interval (the derivative of the polynomial part)."""
    N = series.N if order is None else order
    out = []
    for comp in series.Y:
        acc = comp[N - 1] * (N - 1)
        for n in range(N - 2, 0, -1):
            acc = acc * h + comp[n] * n
        out.append(acc)
    return out
