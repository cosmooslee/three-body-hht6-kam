"""Truncated multivariate polynomial ring over flint's ``arb`` (ball arithmetic).

Elements are the jets of analytic functions of ``nvars`` variables truncated at
total degree ``deg``.  The ring is exact at every degree <= deg: all the
"division" operations used below (inverse, ``a**(-3/2)``) are carried out with a
geometric/binomial series whose remainder is of degree > deg, so it cannot
influence any coefficient of degree <= deg.  There is therefore no truncation
error inside the ring -- only the ball radii produced by arb, which enclose the
rounding of every operation.

An element is a ``list`` of ``len(ctx.mons)`` arb values ordered by
(degree, lexicographic).  ``RElem`` is a thin operator wrapper; the hot loops in
:mod:`kam.series` use the plain lists through :class:`RingContext`.
"""
from __future__ import annotations

from itertools import product

from flint import arb


def _monomials(nvars: int, deg: int):
    out = []
    for d in range(deg + 1):
        for t in product(range(d + 1), repeat=nvars):
            if sum(t) == d:
                out.append(t)
    # sort by degree then lexicographic already; make it deterministic
    out.sort(key=lambda m: (sum(m), m))
    return out


class RingContext:
    def __init__(self, nvars: int = 4, deg: int = 3):
        self.nvars = nvars
        self.deg = deg
        self.mons = _monomials(nvars, deg)
        self.size = len(self.mons)
        self.index = {m: i for i, m in enumerate(self.mons)}
        # multiplication table: (out, i, j) with i <= j
        tbl = []
        mons = self.mons
        for i, mi in enumerate(mons):
            di = sum(mi)
            for j in range(i, len(mons)):
                mj = mons[j]
                if di + sum(mj) > deg:
                    continue
                k = tuple(a + b for a, b in zip(mi, mj))
                tbl.append((self.index[k], i, j))
        # bucket by output index to make the loop tight
        self.table = tbl

    # ---------------------------------------------------------------- helpers
    def zero(self):
        return [arb(0)] * self.size

    def const(self, c):
        z = [arb(0)] * self.size
        z[0] = arb(c) if not isinstance(c, arb) else c
        return z

    def one(self):
        return self.const(1)

    # ------------------------------------------------------------ arithmetic
    def mul(self, A, B):
        C = [arb(0)] * self.size
        tbl = self.table
        for out, i, j in tbl:
            if i == j:
                C[out] += A[i] * A[i] if A is B else A[i] * B[j]
            else:
                C[out] += A[i] * B[j] + A[j] * B[i]
        return C

    def add(self, A, B):
        return [a + b for a, b in zip(A, B)]

    def sub(self, A, B):
        return [a - b for a, b in zip(A, B)]

    def neg(self, A):
        return [-a for a in A]

    def scale(self, c, A):
        c = arb(c) if not isinstance(c, arb) else c
        return [c * a for a in A]

    def inv(self, Q):
        """1/Q truncated at degree ``deg`` (Q[0] must be nonzero)."""
        q0 = Q[0]
        u = [q / q0 for q in Q]
        u[0] = arb(0)                      # u = Q/q0 - 1, no constant term
        acc = self.one()                   # sum (-u)^k
        term = self.one()
        for _ in range(self.deg):
            term = self.mul(term, u)
            term = self.neg(term)
            acc = self.add(acc, term)
        return [a / q0 for a in acc]

    def inv3h(self, Q):
        """Q**(-3/2) truncated at degree ``deg`` (Q[0] > 0).

        (1+x)**(-3/2) = sum_k binom(-3/2,k) x**k,
        binom(-3/2,k) = (-1)^k * (2k+1)!! / (2^k k!)  * ... use the recursion
        c_{k} = c_{k-1} * (-(2k+1))/(2k).
        """
        q0 = Q[0]
        u = [q / q0 for q in Q]
        u[0] = arb(0)
        acc = self.one()
        term = self.one()
        c = arb(1)
        for k in range(1, self.deg + 1):
            c = c * arb(-(2 * k + 1)) / arb(2 * k)
            term = self.mul(term, u)
            acc = self.add(acc, self.scale(c, term))
        f = q0 * q0.sqrt()                 # q0**(3/2)
        return [a / f for a in acc]

    def div(self, A, B):
        return self.mul(A, self.inv(B))

    def sqrt(self, Q):
        """sqrt(Q) (Q[0] > 0) around the constant term."""
        q0 = Q[0]
        s0 = q0.sqrt()
        u = [q / q0 for q in Q]
        u[0] = arb(0)
        acc = self.one()
        term = self.one()
        c = arb(1)
        for k in range(1, self.deg + 1):
            c = c * arb(3 - 2 * k) / arb(2 * k)      # binom(1/2,k)/binom(1/2,k-1)
            term = self.mul(term, u)
            acc = self.add(acc, self.scale(c, term))
        return [a * s0 for a in acc]

    # -------------------------------------------------------------- analysis
    def const_part(self, A):
        return A[0]

    def split(self, A):
        """constant part and the rest"""
        rest = list(A)
        c = A[0]
        rest[0] = arb(0)
        return c, rest

    def max_rad(self, A):
        return max((a.rad() for a in A), default=0)

    def bound(self, A, rho=1.0):
        """Bound sup |A| over the ball |xi| <= rho (componentwise ball if A is
        a list of lists / None -> treat as a single scalar)."""
        tot = arb(0)
        for m, a in zip(self.mons, A):
            d = sum(m)
            tot += abs(a) * arb(rho) ** d
        return tot


class RElem:
    """Operator wrapper around a ring element."""

    __slots__ = ("v", "ctx")

    def __init__(self, ctx: RingContext, v=None):
        self.ctx = ctx
        self.v = ctx.zero() if v is None else v

    @classmethod
    def const(cls, ctx, c):
        return cls(ctx, ctx.const(c))

    def __add__(self, o):
        if isinstance(o, RElem):
            return RElem(self.ctx, self.ctx.add(self.v, o.v))
        v = list(self.v)
        v[0] = v[0] + o
        return RElem(self.ctx, v)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, RElem):
            return RElem(self.ctx, self.ctx.sub(self.v, o.v))
        v = list(self.v)
        v[0] = v[0] - o
        return RElem(self.ctx, v)

    def __rsub__(self, o):
        v = list(self.v)
        v[0] = o - v[0]
        for i in range(1, len(v)):
            v[i] = -v[i]
        return RElem(self.ctx, v)

    def __neg__(self):
        return RElem(self.ctx, self.ctx.neg(self.v))

    def __mul__(self, o):
        if isinstance(o, RElem):
            return RElem(self.ctx, self.ctx.mul(self.v, o.v))
        return RElem(self.ctx, [a * o for a in self.v])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, RElem):
            return RElem(self.ctx, self.ctx.div(self.v, o.v))
        return RElem(self.ctx, [a / o for a in self.v])

    def __rtruediv__(self, o):
        return RElem(self.ctx, self.ctx.div(self.ctx.const(o), self.v))

    def __repr__(self):
        return "RElem(%d monomials)" % self.ctx.size
