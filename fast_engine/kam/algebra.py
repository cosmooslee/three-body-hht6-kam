"""Level-1 algebra: the pointwise arithmetic the series and Taylor models run
on.  Two implementations:

  * :class:`ArbL1`   -- flint ``arb`` balls (the rigorous point / C0, C1 ... runs)
  * :class:`RingL1`  -- truncated polynomial ring over arb (the jets)

Both expose ``zero``, ``one``, ``inv``, ``inv3h`` (a**(-3/2)) and ``sqrt``; the
rest of the arithmetic is the ordinary operators.
"""
from __future__ import annotations

from flint import arb

from .ring import RingContext, RElem


class ArbL1:
    name = "arb"

    @staticmethod
    def zero():
        return arb(0)

    @staticmethod
    def one():
        return arb(1)

    @staticmethod
    def num(s):
        return arb(s)

    @staticmethod
    def inv(a):
        return 1 / a

    @staticmethod
    def inv3h(a):
        return 1 / (a * a.sqrt())

    @staticmethod
    def sqrt(a):
        return a.sqrt()

    @staticmethod
    def is_ball():
        return True


class RingL1:
    name = "ring"

    def __init__(self, ctx: RingContext):
        self.ctx = ctx

    def zero(self):
        return RElem(self.ctx)

    def one(self):
        return RElem(self.ctx, self.ctx.one())

    def num(self, s):
        return RElem(self.ctx, self.ctx.const(s))

    def of(self, coeffs):
        return RElem(self.ctx, list(coeffs))

    def inv(self, a):
        return RElem(self.ctx, self.ctx.inv(a.v))

    def inv3h(self, a):
        return RElem(self.ctx, self.ctx.inv3h(a.v))

    def sqrt(self, a):
        return RElem(self.ctx, self.ctx.sqrt(a.v))

    def is_ball(self):
        return True


def rhs_l1(q1, q2, q3, p1, p2, p3, L1):
    """Vector field of the reduced system, pointwise in the level-1 algebra."""
    r2 = q2 * q2 + q3 * q3
    d = q1 - q2
    u2 = d * d + q3 * q3
    S = q2 * p3 - q3 * p2
    iq1 = L1.inv(q1)
    iq12 = iq1 * iq1
    iq13 = iq12 * iq1
    r3 = L1.inv3h(r2)          # 1/r^3
    u3 = L1.inv3h(u2)          # 1/u^3
    return [
        2 * p1 + p2,
        2 * p2 + p1 + p3 * q3 * iq1 - 2 * (S * q3) * iq12,
        2 * p3 - S * iq1 - (p3 * q2) * iq1 + 2 * (S * q2) * iq12,
        -p3 * S * iq12 + 2 * (S * S) * iq13 - iq12 - d * u3,
        p3 * p3 * iq1 - 2 * (S * p3) * iq12 - q2 * r3 + d * u3,
        -p3 * p2 * iq1 + 2 * (S * p2) * iq12 - q3 * r3 - q3 * u3,
    ]


def hamiltonian_l1(q1, q2, q3, p1, p2, p3, L1):
    r2 = q2 * q2 + q3 * q3
    d = q1 - q2
    u2 = d * d + q3 * q3
    S = q2 * p3 - q3 * p2
    iq1 = L1.inv(q1)
    return (p1 * p1 + p2 * p2 + p3 * p3 + p1 * p2 + (S * S) * iq1 * iq1
            - p3 * S * iq1 - iq1 - L1.inv(L1.sqrt(r2)) - L1.inv(L1.sqrt(u2)))
