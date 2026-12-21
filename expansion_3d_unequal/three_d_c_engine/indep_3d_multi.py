"""Independent stage-1 verifier (235-bit fixed point) for 3D three-body
orbits (m1 = m2 = 1, arbitrary rational m3 >= 0.4) in the SO(3)-reduced 8D
canonical chart.

Generalization of three_d_pilot/indep_3d.py (read-only original; this is a
separate copy in three_d_c_engine/).  Differences from the pilot version:
  * masses (1, 1, m3) enter as exact rational constants taken from the
    orbit's frame.json (m3 field): mu12 = 1/2, mu3 = 2 m3/(2+m3),
    c13 = c23 = 1/2, U = 1/a + m3/d13 + m3/d23, S6 / embed use m3/(2+m3);
  * the phi shift of the final and T/2 landings is read from the orbit's
    jet_<tag>.json (shift_final_n, shift_half_n, in turns of 2 pi);
  * the delivered box radius is whatever X = centre +- r the orbit's jet
    carries (r = 1e-29 for the multi-orbit runs); the chain tolerance claim
    is --width (1e-22 for the multi-orbit runs);
  * the local Gronwall tube bound (the initial perturbation bound inside a
    single step) is the separate parameter --eps (default = --width).  For
    the multi-orbit runs --eps 1e-24 is used: the claimed chain width 1e-22
    times the step gain 2^(ceil 2L) (~2^67 at the closest approach) would
    exceed the chart denominators, while the measured chain peak deviation
    (~1e-25) stays below 1e-24; the proof checks BOTH moff <= width and
    moff <= eps, so the tighter bound is established a posteriori;
  * all inputs are read from the orbit directory (--dir orbits/<tag>:
    plan.json, frame.json, jet_<tag>.json) and results go to
    <dir>/independent1.json.

Original design notes follow.

Orbit in the SO(3)-reduced 8D canonical chart

    y = (a, b, c, pa, pb, pc, Z, phi)

(on the leaf |M| = mu; {Z, phi} = 1 with
 M = sqrt(mu^2 - Z^2) (cos(phi) f1 + sin(phi) f2) + Z f3).

Self-contained: it imports no producer module (chart3d, chart8d, local8d,
valid8d, section8d, ring6d) and no other certifier.  Everything is re-derived
here from the reduced Hamiltonian in its 9D Poisson formulation:

    H(q,p,M) = 1/2 M^T I(q)^-1 M + 1/2 pi^T G(q)^-1 pi - U(q),
    pi = p - beta(q) u3,  u = I(q)^-1 M,  beta = (0, -mu3 c, mu3 b),

transported to the sphere chart M(Z,phi):

    f(y) = J_can grad_y H8(y),   H8(y) = H(q, p, M(Z,phi)),

i.e. adot = H_pa, bdot = H_pb, cdot = H_pc, padot = -H_a, ..., Zdot = H_phi,
phidot = -H_Z (canonical coordinates; checked against the explicit Poisson
field Mdot = M x (dH/dM) in the validation run).  The vector field and its
8x8 Jacobian (full Hessian of H8 by a second-order forward jet over TM2) are
therefore obtained by automatic differentiation of a single scalar function.
The spatial three-body chart has no singularity on the orbit (a>0, c>0,
|Z|<mu).

Arithmetic (same design as batch/independent_batch.py v2 and
expansion_3d_unequal/indep_unequal.py):

  * 235-bit fixed point integers for Ball (centre, radius), TM (degree 45
    Taylor polynomial in z = t/h with uniform error) and TM2 (candidate and
    trial-tube error channels);
  * a Gronwall step: the candidate path is an untrusted Picard series
    (flint arb_series); its defect is enclosed in TM/TM2 integer Taylor
    arithmetic and (init + eps + defect)*gain < tube is checked with the
    standard Gronwall factor gain = ceil(exp(L));
  * the tangent equation is solved by its Taylor recursion along the
    polynomial Jacobian A0 = h Df(P) to degree D = 45; the residual is
    bounded in exact integer polynomial arithmetic;
  * the chain is kept re-centred: x = mc + W uc, W (I+S) encloses the tangent
    product, so the box enclosure stays |W| * r instead of growing like
    |mid| * rad per composition;
  * the section is b = 0 (x.y = 0), x6 = (a, c, Z, pa, pc, phi); the landing
    map is the event-normalised projection of the 8D flow to x6, and the
    Krawczyk test is run in 6D on the delivered box X = centre +- 1e-33
    (plus the companion T/2 S-fixed box and the reversor S6(K) in X);
  * sqrt/sin/cos/atan2 on Ball go through flint arb at BITS+64 guard bits
    and are converted outward to the fixed grid.

Usage: python3 indep_3d_multi.py [WORKERS] [--dir ORBIT_DIR] [--width W]
       [--eps E] [--order N] [--budget SECONDS] [--jet FILE]
       [--shift-final N] [--shift-half N]
Writes <ORBIT_DIR>/independent1.json; step pieces are cached in
<ORBIT_DIR>/indep3d.p{k}.jsonl.

Only files below three-body-kam/expansion_3d_unequal/three_d_c_engine/ are
written; three_d_pilot/ is never modified.
"""

import sys
import os
import json
import math
import time
import multiprocessing
import hashlib
from fractions import Fraction as Q
from pathlib import Path

from flint import fmpz_poly, arb, arb_series, ctx, arb_mat

BITS = 235
ONE = 1 << BITS
ORDER = 56          # Taylor degree in z = t/h (degree 45 leaves ~1e-48
                    # truncation in sqrt(mu^2-Z^2)/sin(phi) compositions)
D = ORDER - 1

IDS = (0, 2, 6, 3, 5, 7)        # x6 = (a, c, Z, pa, pc, phi) in y8
SEC = 1                         # section coordinate: b
PLAN_FILE = None                # optional --plan override (refined plan)

# ---------------------------------------------------------------------------
# Mass constants (m1 = m2 = 1, m3 arbitrary rational; set by set_mass)
# ---------------------------------------------------------------------------
M3 = Q(1)                       # m3
MU12 = Q(1, 2)                  # m1 m2 / (m1 + m2)
MU3 = Q(2, 3)                   # m3 (m1 + m2) / (m1 + m2 + m3)
C13 = Q(1, 2)                   # m2 / (m1 + m2)
C23 = Q(1, 2)                   # m1 / (m1 + m2)
M3M = Q(1, 3)                   # m3 / (m1 + m2 + m3)
M12M = Q(2, 3)                  # (m1 + m2) / (m1 + m2 + m3)


def set_mass(m3):
    global M3, MU3, M3M, M12M
    M3 = Q(m3)
    check(M3 > 0, "mass")
    MU3 = 2 * M3 / (2 + M3)
    M3M = M3 / (2 + M3)
    M12M = Q(2) / (2 + M3)


def kconst(C, fr):
    """Constant of the ring with constructor C(num, den) from a Fraction."""
    return C(fr.numerator, fr.denominator)


def kball(fr):
    return c_ball(fr.numerator, fr.denominator)


def ktm2(fr):
    return c_tm2(fr.numerator, fr.denominator)


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def ceil(a, b=None):
    b = ONE if b is None else b
    return -((-a) // b)


def encode(x):
    return round(Q(x) * ONE)


def dyadic(x):
    x = Q(x)
    check((ONE * x).denominator == 1, "not on verifier grid")
    return int(ONE * x)


def propose(x):
    return arb((int(x), -BITS))


def approx(x):
    m, e = x.mid().man_exp()
    s = e + BITS
    n = int(m)
    return n << s if s >= 0 else n >> -s


def poly(a):
    return fmpz_poly([approx(c) for c in a])


def pn(a):
    return sum(map(abs, map(int, a.coeffs())))


# ---------------------------------------------------------------------------
# Ball: integer centre m and integer radius e, units 2**-BITS
# ---------------------------------------------------------------------------
class Ball:
    __slots__ = ("m", "e")

    def __init__(self, m, e=0):
        self.m = int(m)
        self.e = int(e)
        check(self.e >= 0, "radius")

    def bound(self):
        return abs(self.m) + self.e

    def __add__(self, b):
        if isinstance(b, int):
            b = Ball(b * ONE)
        if not isinstance(b, Ball):
            return NotImplemented
        return Ball(self.m + b.m, self.e + b.e)

    __radd__ = __add__

    def __sub__(self, b):
        if isinstance(b, int):
            b = Ball(b * ONE)
        if not isinstance(b, Ball):
            return NotImplemented
        return Ball(self.m - b.m, self.e + b.e)

    def __rsub__(self, b):
        return (-self) + b

    def __neg__(self):
        return Ball(-self.m, self.e)

    def __mul__(self, b):
        if isinstance(b, int):
            return Ball(self.m * b, self.e * abs(b))
        if not isinstance(b, Ball):
            return NotImplemented
        return Ball(self.m * b.m // ONE, 1 + ceil(abs(self.m) * b.e + self.e * b.bound()))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            b = Ball(b * ONE)
        if not isinstance(b, Ball):
            return NotImplemented
        check(abs(b.m) > b.e, "division by interval containing zero")
        m = (ONE * self.m) // b.m
        return Ball(
            m, ceil(self.e * ONE + abs(m) * b.e + abs(ONE * self.m - m * b.m), abs(b.m) - b.e)
        )

    def qmul(self, num, den=1):
        num, den = int(num), int(den)
        if den < 0:
            num, den = -num, -den
        if den == 1 and num == 1:
            return self
        if num >= 0:
            lo = ((self.m - self.e) * num) // den
            hi = ((self.m + self.e) * num) // den + 1
        else:
            lo = ((self.m + self.e) * num) // den
            hi = ((self.m - self.e) * num) // den + 1
        return Ball((lo + hi) // 2, ceil(hi - lo, 2))

    def inv(self):
        return one / self

    def sqrt(self):
        check(self.m > self.e, "sqrt branch")
        a = math.isqrt((self.m - self.e) * ONE)
        b = math.isqrt((self.m + self.e) * ONE) + 1
        return Ball((a + b) // 2, ceil(b - a, 2))

    # transcendental functions: flint arb at BITS+64 guard bits, outward grid
    def _arb(self):
        mm = arb(self.m) / arb(ONE)
        if self.e == 0:
            return mm
        ee = arb(self.e) / arb(ONE)
        return mm.union(mm + ee).union(mm - ee)

    def sin(self):
        return _from_arb_with_guard(lambda a: a.sin(), self)

    def cos(self):
        return _from_arb_with_guard(lambda a: a.cos(), self)

    def positive(self):
        return self.m > self.e

    def negative(self):
        return self.m < -self.e


def _from_arb(y, pad=8):
    lo = Q(str(y.lower().fmpq()))
    hi = Q(str(y.upper().fmpq()))
    if lo > hi:
        lo, hi = hi, lo
    L = math.floor(lo * ONE)
    R = math.ceil(hi * ONE)
    return Ball((L + R) // 2, ceil(R - L, 2) + pad)


def _from_arb_with_guard(fn, x):
    old = ctx.prec
    ctx.prec = BITS + 64
    try:
        r = _from_arb(fn(x._arb()))
    finally:
        ctx.prec = old
    return r


def atan2_ball(y, x):
    old = ctx.prec
    ctx.prec = BITS + 64
    try:
        r = _from_arb(arb.atan2(y._arb(), x._arb()))
    finally:
        ctx.prec = old
    return r


one = Ball(ONE)
zero = Ball(0)


# ---------------------------------------------------------------------------
# TM: degree-45 polynomial in z = t/h, coefficients integer / ONE, uniform
# error e / ONE on |z| <= 1.
# ---------------------------------------------------------------------------
class TM:
    __slots__ = ("p", "e", "n")

    def __init__(self, p, e=0):
        self.p = p if isinstance(p, fmpz_poly) else fmpz_poly([p])
        self.e = e
        self.n = pn(self.p)

    def __neg__(self):
        return TM(-self.p, self.e)

    def __add__(self, x):
        if isinstance(x, int):
            x = TM(x * ONE)
        if not isinstance(x, TM):
            return NotImplemented
        return TM(self.p + x.p, self.e + x.e)

    __radd__ = __add__

    def __sub__(self, x):
        if isinstance(x, int):
            x = TM(x * ONE)
        if not isinstance(x, TM):
            return NotImplemented
        return TM(self.p - x.p, self.e + x.e)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        if isinstance(x, int):
            return TM(self.p * x, self.e * abs(x))
        if not isinstance(x, TM):
            return NotImplemented
        a = self.p * x.p
        e = ceil((self.n + self.e) * x.e + self.e * x.n) + len(a)
        w = a // ONE
        return TM(w.truncate(ORDER), e + pn(w.right_shift(ORDER)))

    __rmul__ = __mul__

    def qmul(self, num, den=1):
        num, den = int(num), int(den)
        if den < 0:
            num, den = -num, -den
        if den == 1 and num == 1:
            return self
        if den == 1:
            return TM(self.p * num, self.e * abs(num))
        p = fmpz_poly([(int(k) * num) // den for k in self.p.coeffs()])
        return TM(p, ceil(self.e * abs(num), den) + len(self.p))

    def bound(self):
        return self.n + self.e

    def tube(self):
        c0 = int(self.p[0])
        return Ball(c0, self.bound() - abs(c0))

    def at1(self):
        return Ball(int(self.p(1)), self.e)

    def der(self):
        check(self.e == 0, "only differentiate exact polynomials")
        return TM(self.p.derivative())

    def inv(self):
        check(self.tube().positive(), "denominator branch")
        old = ctx.cap
        ctx.cap = ORDER
        try:
            y = arb_series([propose(k) for k in self.p.coeffs()])
            a = TM(poly(y.inv().coeffs()))
        finally:
            ctx.cap = old
        check(a.tube().positive(), "inverse sign")
        err = ((self * a) - TM(ONE)).bound()
        check(2 * err < ONE, "reciprocal residual")
        return TM(a.p, ceil(2 * a.n * err))

    def __truediv__(self, o):
        if isinstance(o, int):
            o = TM(o * ONE)
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o


# ---------------------------------------------------------------------------
# TM2: same polynomial p, two independent uniform error channels e0 (value at
# the candidate path) and e1 (value inside the trial tube).
# ---------------------------------------------------------------------------
class TM2:
    __slots__ = ("p", "e0", "e1", "n")

    def __init__(self, p, e0=0, e1=0):
        self.p = p if isinstance(p, fmpz_poly) else fmpz_poly([p])
        self.e0 = e0
        self.e1 = e1
        self.n = pn(self.p)

    def __neg__(self):
        return TM2(-self.p, self.e0, self.e1)

    def __add__(self, x):
        if isinstance(x, int):
            x = TM2(x * ONE)
        if not isinstance(x, TM2):
            return NotImplemented
        return TM2(self.p + x.p, self.e0 + x.e0, self.e1 + x.e1)

    __radd__ = __add__

    def __sub__(self, x):
        if isinstance(x, int):
            x = TM2(x * ONE)
        if not isinstance(x, TM2):
            return NotImplemented
        return TM2(self.p - x.p, self.e0 + x.e0, self.e1 + x.e1)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        if isinstance(x, int):
            return TM2(self.p * x, self.e0 * abs(x), self.e1 * abs(x))
        if not isinstance(x, TM2):
            return NotImplemented
        a = self.p * x.p
        w = a // ONE
        trunc = len(a) + pn(w.right_shift(ORDER))
        e0 = ceil((self.n + self.e0) * x.e0 + self.e0 * x.n) + trunc
        e1 = ceil((self.n + self.e1) * x.e1 + self.e1 * x.n) + trunc
        return TM2(w.truncate(ORDER), e0, e1)

    __rmul__ = __mul__

    def qmul(self, num, den=1):
        num, den = int(num), int(den)
        if den < 0:
            num, den = -num, -den
        if den == 1 and num == 1:
            return self
        if den == 1:
            return TM2(self.p * num, self.e0 * abs(num), self.e1 * abs(num))
        p = fmpz_poly([(int(k) * num) // den for k in self.p.coeffs()])
        add = len(self.p)
        return TM2(p, ceil(self.e0 * abs(num), den) + add, ceil(self.e1 * abs(num), den) + add)

    def bound(self):
        return self.n + self.e1

    def tube(self):
        c0 = int(self.p[0])
        return Ball(c0, self.bound() - abs(c0))

    def inv(self):
        check(self.tube().positive(), "denominator branch")
        old = ctx.cap
        ctx.cap = ORDER
        try:
            y = arb_series([propose(k) for k in self.p.coeffs()])
            a = TM2(poly(y.inv().coeffs()))
        finally:
            ctx.cap = old
        check(a.tube().positive(), "inverse sign")
        t = (self * a) - TM2(ONE)
        err0 = t.n + t.e0
        err1 = t.n + t.e1
        check(2 * err0 < ONE and 2 * err1 < ONE, "reciprocal residual")
        return TM2(a.p, ceil(2 * a.n * err0), ceil(2 * a.n * err1))

    def __truediv__(self, o):
        if isinstance(o, int):
            o = TM2(o * ONE)
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    # ---- sqrt
    def sqrt(self):
        check(self.tube().positive(), "sqrt branch")
        old = ctx.cap
        ctx.cap = ORDER
        try:
            y = arb_series([propose(k) for k in self.p.coeffs()])
            q = poly(y.sqrt().coeffs())
        finally:
            ctx.cap = old
        A = TM2(q)
        res = (A * A) - self
        d0 = res.n + res.e0
        d1 = res.n + res.e1
        check(d1 < ONE, "sqrt residual")
        cs = [int(k) for k in self.p.coeffs()]
        cq = [int(k) for k in A.p.coeffs()]
        sp = sum(abs(k) for k in cs[1:])
        sq = sum(abs(k) for k in cq[1:])
        e_out = []
        for d, e in ((d0, self.e0), (d1, self.e1)):
            xlo = cs[0] - sp - e
            alo = cq[0] - sq
            check(xlo > 0 and alo > 0, "sqrt lower bound")
            den = math.isqrt(xlo * ONE) + alo        # units of ONE, lower bound
            e_out.append(-((-d * ONE) // den))
        return TM2(A.p, e_out[0], e_out[1])

    # ---- sin / cos by Taylor composition in d = x - c
    def _sincos(self):
        p = self.p
        cs = [int(k) for k in p.coeffs()]
        dco = fmpz_poly([0] + cs[1:])
        sp = sum(abs(k) for k in cs[1:])
        emax = max(self.e0, self.e1)
        delta = Q(sp + emax, ONE)
        eps = Q(1, 1 << (BITS + 8))
        M = 1
        f = 1
        while True:
            M += 1
            f *= M
            if delta ** M / f <= eps:
                break
            check(M < 4 * ORDER + 40, "sincos degree")
        # d = x - c (c = p[0]/ONE), error channels unchanged
        d = TM2(dco, self.e0, self.e1)
        d2 = d * d
        # Horner coefficients: sin(d) = d * sum_j (-1)^j d2^j / (2j+1)!
        #                     cos(d) = sum_j (-1)^j d2^j / (2j)!
        J = M // 2 + 1
        old_cap = ctx.cap
        ctx.cap = ORDER
        try:
            sacc = None
            cacc = None
            for j in range(J, -1, -1):
                k = 2 * j + 1
                if k <= M:
                    coef = Q((-1) ** j, math.factorial(k))
                    cc = TM2(fmpz_poly([encode(coef)]), 1, 1)
                    sacc = cc if sacc is None else sacc * d2 + cc
                k = 2 * j
                coef = Q((-1) ** j, math.factorial(k)) if k >= 0 else Q(0)
                if k <= M:
                    cc = TM2(fmpz_poly([encode(coef)]), 1, 1)
                    cacc = cc if cacc is None else cacc * d2 + cc
            sd = d * sacc
            cd = cacc
            # sin(c), cos(c) balls at BITS+64 guard, converted outward
            cfrac = Q(cs[0], ONE)
            old = ctx.prec
            ctx.prec = BITS + 64
            try:
                ab_c = arb(cfrac.numerator) / arb(cfrac.denominator)
                sb = _from_arb(ab_c.sin())
                cb = _from_arb(ab_c.cos())
            finally:
                ctx.prec = old
            # remainder: <= 2 * delta^M / M!  (both sin and cos)
            rem = ceil(2 * delta ** M / f * ONE) + 1
            s_const = TM2(fmpz_poly([sb.m]), sb.e + rem, sb.e + rem)
            c_const = TM2(fmpz_poly([cb.m]), cb.e + rem, cb.e + rem)
            sres = s_const * cd + c_const * sd
            cres = c_const * cd - s_const * sd
        finally:
            ctx.cap = old_cap
        return sres, cres

    def sin(self):
        return self._sincos()[0]

    def cos(self):
        return self._sincos()[1]


# ---------------------------------------------------------------------------
# First-order forward jet (generic over a base ring)
# ---------------------------------------------------------------------------
class Jet:
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v = v
        self.g = list(g)

    def __neg__(self):
        return Jet(-self.v, [-a for a in self.g])

    def __add__(self, o):
        if isinstance(o, Jet):
            return Jet(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])
        return Jet(self.v + o, list(self.g))

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Jet):
            return Jet(self.v - o.v, [a - b for a, b in zip(self.g, o.g)])
        return Jet(self.v - o, list(self.g))

    def __rsub__(self, o):
        return Jet(o - self.v, [-a for a in self.g])

    def __mul__(self, o):
        if isinstance(o, Jet):
            return Jet(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.g, o.g)])
        return Jet(self.v * o, [a * o for a in self.g])

    __rmul__ = __mul__

    def inv(self):
        iv = self.v.inv() if hasattr(self.v, "inv") else 1 / self.v
        iv2 = iv * iv
        return Jet(iv, [-(iv2 * a) for a in self.g])

    def __truediv__(self, o):
        if isinstance(o, Jet):
            return self * o.inv()
        return self * (o.inv() if hasattr(o, "inv") else 1 / o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def sqrt(self):
        s = self.v.sqrt()
        two_s = s + s
        return Jet(s, [a / two_s for a in self.g])

    def sin(self):
        s, c = self.v.sin(), self.v.cos()
        return Jet(s, [c * a for a in self.g])

    def cos(self):
        s, c = self.v.sin(), self.v.cos()
        return Jet(c, [-(s * a) for a in self.g])


# ---------------------------------------------------------------------------
# Second-order forward jet: value, gradient and symmetric Hessian (n = 8)
# ---------------------------------------------------------------------------
class Jet2:
    __slots__ = ("v", "g", "h", "n")

    def __init__(self, v, g, h):
        self.v = v
        self.g = list(g)
        self.h = h
        self.n = len(self.g)

    def __neg__(self):
        n = self.n
        return Jet2(-self.v, [-a for a in self.g],
                    [[-self.h[i][j] for j in range(n)] for i in range(n)])

    def __add__(self, o):
        if isinstance(o, Jet2):
            n = self.n
            return Jet2(self.v + o.v, [a + b for a, b in zip(self.g, o.g)],
                        [[self.h[i][j] + o.h[i][j] for j in range(n)] for i in range(n)])
        return Jet2(self.v + o, list(self.g), self.h)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Jet2):
            return self + (-o)
        return Jet2(self.v - o, list(self.g), self.h)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        n = self.n
        if isinstance(o, Jet2):
            v = self.v * o.v
            g = [a * o.v + self.v * b for a, b in zip(self.g, o.g)]
            h = [[None] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    val = (self.h[i][j] * o.v + self.v * o.h[i][j]
                           + self.g[i] * o.g[j] + self.g[j] * o.g[i])
                    h[i][j] = val
                    h[j][i] = val
            return Jet2(v, g, h)
        return Jet2(self.v * o, [a * o for a in self.g],
                    [[self.h[i][j] * o for j in range(n)] for i in range(n)])

    __rmul__ = __mul__

    def inv(self):
        n = self.n
        iv = self.v.inv() if hasattr(self.v, "inv") else 1 / self.v
        iv2 = iv * iv
        g = [-(iv2 * a) for a in self.g]
        h = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                val = iv2 * iv * (self.g[i] * self.g[j] + self.g[j] * self.g[i]) \
                    - iv2 * self.h[i][j]
                h[i][j] = val
                h[j][i] = val
        return Jet2(iv, g, h)

    def __truediv__(self, o):
        if isinstance(o, Jet2):
            return self * o.inv()
        return self * (o.inv() if hasattr(o, "inv") else 1 / o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def sqrt(self):
        n = self.n
        s = self.v.sqrt()
        two_s = s + s
        g = [a / two_s for a in self.g]
        v3 = s * s * s
        four_v3 = (v3 + v3) + (v3 + v3)
        h = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                val = self.h[i][j] / two_s - (self.g[i] * self.g[j]) / four_v3
                h[i][j] = val
                h[j][i] = val
        return Jet2(s, g, h)

    def sin(self):
        n = self.n
        sv, cv = self.v.sin(), self.v.cos()
        g = [cv * a for a in self.g]
        h = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                val = cv * self.h[i][j] - sv * (self.g[i] * self.g[j])
                h[i][j] = val
                h[j][i] = val
        return Jet2(sv, g, h)

    def cos(self):
        n = self.n
        sv, cv = self.v.sin(), self.v.cos()
        g = [-(sv * a) for a in self.g]
        h = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                val = -(sv * self.h[i][j]) - cv * (self.g[i] * self.g[j])
                h[i][j] = val
                h[j][i] = val
        return Jet2(cv, g, h)


# ---------------------------------------------------------------------------
# Ring constants
# ---------------------------------------------------------------------------
def c_tm2(num, den=1):
    return TM2(fmpz_poly([encode(Q(num, den))]), 1, 1)


def cball_tm2(b):
    return TM2(fmpz_poly([b.m]), b.e, b.e)


def c_arb(num, den=1):
    return arb(num) / arb(den)


def c_ball(num, den=1):
    return Ball(encode(Q(num, den)), 1)


def ball_to_arb(b):
    return b._arb()


def arb_to_ball(x, pad=8):
    return _from_arb(x, pad=pad)


# ---------------------------------------------------------------------------
# Reduced Hamiltonian and 8D chart field
# ---------------------------------------------------------------------------
def H9_generic(q, p, M, C):
    """H(q,p,M) = 1/2 M^T I^-1 M + 1/2 pi^T G^-1 pi - U, masses (1,1,m3)."""
    a, b, c = q
    pa, pb, pc = p
    M0, M1, M2 = M
    mu12 = kconst(C, MU12)
    mu3 = kconst(C, MU3)
    c13 = kconst(C, C13)
    c23 = kconst(C, C23)
    two = C(2)
    a2, b2, c2 = a * a, b * b, c * c
    I33 = mu12 * a2 + mu3 * (b2 + c2)
    det = mu12 * mu3 * a2 * c2
    u1 = ((mu12 * a2 + mu3 * b2) * M0 + mu3 * b * c * M1) / det
    u2 = (mu3 * b * c * M0 + mu3 * c2 * M1) / det
    u3 = M2 / I33
    pi2 = pb - (-mu3 * c) * u3
    pi3 = pc - (mu3 * b) * u3
    G22 = mu3 - mu3 * mu3 * c2 / I33
    G33 = mu3 - mu3 * mu3 * b2 / I33
    G23 = mu3 * mu3 * b * c / I33
    detG = G22 * G33 - G23 * G23
    H1 = (M0 * u1 + M1 * u2 + M2 * u3) / two
    H2 = (pa * pa / mu12 + (G33 * pi2 * pi2 - two * G23 * pi2 * pi3 + G22 * pi3 * pi3) / detG) / two
    d13 = ((c13 * a - b) * (c13 * a - b) + c2).sqrt()
    d23 = ((c23 * a + b) * (c23 * a + b) + c2).sqrt()
    U = C(1) * a.inv() + kconst(C, M3) * d13.inv() + kconst(C, M3) * d23.inv()
    return H1 + H2 - U


def H8_generic(y, C, fr, mu):
    """H8(y) = H(q, p, M(Z,phi)); y = (a,b,c,pa,pb,pc,Z,phi).

    C(num, den) is a constant in the ring of y; fr = (f1, f2, f3) and mu are
    ring constants."""
    a, b, c, pa, pb, pc, Z, phi = y
    f1, f2, f3 = fr
    r = (mu * mu - Z * Z).sqrt()
    co = phi.cos()
    si = phi.sin()
    M0 = r * (co * f1[0] + si * f2[0]) + Z * f3[0]
    M1 = r * (co * f1[1] + si * f2[1]) + Z * f3[1]
    M2 = r * (co * f1[2] + si * f2[2]) + Z * f3[2]
    return H9_generic([a, b, c], [pa, pb, pc], [M0, M1, M2], C)


def _signs():
    # f = [g3, g4, g5, -g0, -g1, -g2, g7, -g6]
    idx = (3, 4, 5, 0, 1, 2, 7, 6)
    sgn = (1, 1, 1, -1, -1, -1, 1, -1)
    return idx, sgn


def field_from_jet(H, J):
    """From H8 on an 8-variable jet: f = J_can grad H, Jac = J_can Hess H."""
    idx, sgn = _signs()
    f = [H.g[idx[i]] if sgn[i] > 0 else -H.g[idx[i]] for i in range(8)]
    Jm = [[J.h[idx[i]][j] if sgn[i] > 0 else -J.h[idx[i]][j] for j in range(8)]
          for i in range(8)]
    return f, Jm


def field_value_jet(y, C, fr, mu):
    """8D field value via grad_y H8 on a first-order 8-variable jet."""
    one = C(1)
    zero = one - one
    n = 8
    jets = [Jet(y[i], [one if i == j else zero for j in range(n)]) for i in range(n)]
    H = H8_generic(jets, C, fr, mu)
    idx, sgn = _signs()
    return [H.g[idx[i]] if sgn[i] > 0 else -H.g[idx[i]] for i in range(n)]


def field_jac_jet2(xs, C, fr, mu):
    """xs: 8 base-ring elements (TM2).  Returns (f, J) via Hessian of H8."""
    one = C(1)
    zero = one - one
    n = 8
    jets = []
    for i in range(n):
        g = [one if i == j else zero for j in range(n)]
        h = [[zero for _ in range(n)] for _ in range(n)]
        jets.append(Jet2(xs[i], g, h))
    H = H8_generic(jets, C, fr, mu)
    return field_from_jet(H, H)


def vector_generic(y, C, fr, mu):
    """8D chart field at base-ring y (arb_series or Ball).

    Uses the explicit qdot = G^-1 pi, the 3-variable forward jet of H9 for
    pdot = -dH/dq, and omega = dH/dM = u - (0,0,beta.qdot/I33) for Mdot."""
    a, b, c, pa, pb, pc, Z, phi = y
    f1, f2, f3 = fr
    mu12 = kconst(C, MU12)
    mu3 = kconst(C, MU3)
    a2, b2, c2 = a * a, b * b, c * c
    r = (mu * mu - Z * Z).sqrt()
    co = phi.cos()
    si = phi.sin()
    M0 = r * (co * f1[0] + si * f2[0]) + Z * f3[0]
    M1 = r * (co * f1[1] + si * f2[1]) + Z * f3[1]
    M2 = r * (co * f1[2] + si * f2[2]) + Z * f3[2]
    I33 = mu12 * a2 + mu3 * (b2 + c2)
    det = mu12 * mu3 * a2 * c2
    u1 = ((mu12 * a2 + mu3 * b2) * M0 + mu3 * b * c * M1) / det
    u2 = (mu3 * b * c * M0 + mu3 * c2 * M1) / det
    u3 = M2 / I33
    beta2 = -mu3 * c
    beta3 = mu3 * b
    pi1 = pa
    pi2 = pb - beta2 * u3
    pi3 = pc - beta3 * u3
    G22 = mu3 - mu3 * mu3 * c2 / I33
    G33 = mu3 - mu3 * mu3 * b2 / I33
    G23 = mu3 * mu3 * b * c / I33
    detG = G22 * G33 - G23 * G23
    qd1 = pi1 / mu12
    qd2 = (G33 * pi2 - G23 * pi3) / detG
    qd3 = (-G23 * pi2 + G22 * pi3) / detG
    # pdot = -dH/dq at fixed p, M (3-variable forward jet of H9)
    one = C(1)
    z0 = one - one
    qj = [Jet(qi, [one if i == j else z0 for j in range(3)]) for i, qi in enumerate([a, b, c])]
    Hq = H9_generic(qj, [pa, pb, pc], [M0, M1, M2], C)
    pd1, pd2, pd3 = -Hq.g[0], -Hq.g[1], -Hq.g[2]
    bq = beta2 * qd2 + beta3 * qd3
    om1, om2, om3 = u1, u2, u3 - bq / I33
    Md0 = M1 * om3 - M2 * om2
    Md1 = M2 * om1 - M0 * om3
    Md2 = M0 * om2 - M1 * om1
    zdot = Md0 * f3[0] + Md1 * f3[1] + Md2 * f3[2]
    eph0 = co * f2[0] - si * f1[0]
    eph1 = co * f2[1] - si * f1[1]
    eph2 = co * f2[2] - si * f1[2]
    phidot = (Md0 * eph0 + Md1 * eph1 + Md2 * eph2) / r
    return [qd1, qd2, qd3, pd1, pd2, pd3, zdot, phidot]


# ---------------------------------------------------------------------------
# Frame constants (data, not code): frame.json of the orbit directory
# ---------------------------------------------------------------------------
class Frame:
    __slots__ = ("f1", "f2", "f3", "mu", "E", "L0", "T", "x6star", "y8star",
                 "idx", "m3")


def load_frame(folder=None):
    folder = Path(folder or Path(__file__).resolve().parent)
    pth = folder / "frame.json"
    if not pth.exists():
        pth = folder / "frame8d.json"
    d = json.loads(pth.read_text())
    # masses (m1 = m2 = 1, m3) of this orbit
    set_mass(Q(str(d.get("m3", "1"))))
    fr = Frame()
    fr.idx = d.get("idx")
    fr.m3 = str(d.get("m3", "1"))
    fr.f1 = [arb(s) for s in d["f1"]]
    fr.f2 = [arb(s) for s in d["f2"]]
    fr.f3 = [arb(s) for s in d["f3"]]
    fr.mu = arb(d["mu"])
    fr.E = arb(d["E"])
    fr.L0 = [arb(s) for s in d["L0"]]
    fr.T = arb(d["T"])
    fr.x6star = [arb(s) for s in d["x6star"]]
    fr.y8star = [arb(s) for s in d["y8star"]]
    return fr


def frame_balls(fr):
    """Fixed-point Ball constants of the frame (outward)."""
    f1 = [arb_to_ball(a) for a in fr.f1]
    f2 = [arb_to_ball(a) for a in fr.f2]
    f3 = [arb_to_ball(a) for a in fr.f3]
    mu = arb_to_ball(fr.mu)
    E = arb_to_ball(fr.E)
    L0 = [arb_to_ball(a) for a in fr.L0]
    T = arb_to_ball(fr.T)
    return f1, f2, f3, mu, E, L0, T


# ---------------------------------------------------------------------------
# Taylor-model step: candidates, path, tangent, step
# ---------------------------------------------------------------------------
def candidates(p, h, fr_arb, mu_arb):
    ctx.prec = BITS
    fs = [propose(z) for z in p]
    Hh = propose(h)
    x = [arb_series([v], prec=ORDER) for v in fs]
    for j in range(1, ORDER):
        ctx.cap = j + 1
        x = [arb_series(w.coeffs()) for w in x]
        x = [(f * Hh).integral() + a for a, f in zip(fs, vector_generic(x, c_arb, fr_arb, mu_arb))]
    ctx.cap = ORDER
    return [TM(poly(w)) for w in x]


def tangent(A0):
    coeff = [arb_mat(8, 8, [propose(w.p[k]) for r in A0 for w in r]) for k in range(D)]
    v = [arb_mat(8, 8, [int(i == j) for i in range(8) for j in range(8)])]
    for k in range(D):
        y = coeff[k]
        for l in range(k):
            y = y + coeff[l] * v[k - l]
        v.append(y / (k + 1))
    return [[TM(fmpz_poly([approx(w[i, j]) for w in v])) for j in range(8)] for i in range(8)]


def dual_pair(P, tube, fr_tm2, mu_tm2):
    x = [TM2(v.p, 0, tube) for v in P]
    one = TM2(fmpz_poly([ONE]))
    zero = TM2(fmpz_poly([0]))
    jets = []
    for i in range(8):
        g = [one if i == j else zero for j in range(8)]
        h = [[zero for _ in range(8)] for _ in range(8)]
        jets.append(Jet2(x[i], g, h))
    H = H8_generic(jets, c_tm2, fr_tm2, mu_tm2)
    idx, sgn = _signs()
    f = [H.g[idx[i]] if sgn[i] > 0 else -H.g[idx[i]] for i in range(8)]
    J = [[H.h[idx[i]][j] if sgn[i] > 0 else -H.h[idx[i]][j] for j in range(8)]
         for i in range(8)]
    return f, J


def path(p, h, width, fr_tm2, mu_tm2, fr_arb, mu_arb, stats=None):
    check(h > 0, "step length")
    P = candidates(p, h, fr_arb, mu_arb)
    H = TM(h)
    init = max(abs(int(x.p[0]) - a) for x, a in zip(P, p))
    tube = ceil(ONE, 10 ** 21)
    ok = False
    for _ in range(64):
        f2, J2 = dual_pair(P, tube, fr_tm2, mu_tm2)
        rhs = [TM(w.p, w.e0) for w in f2]
        defect = max((x.der() - H * v).bound() for x, v in zip(P, rhs))
        Jt = [[TM(w.p, w.e1) for w in r] for r in J2]
        At = [[H * v for v in r] for r in Jt]
        L = rownorm(At)
        gain = gronwall_gain(L)
        if (init + width + defect) * gain < tube:
            ok = True
            break
        tube *= 4
    if not ok:
        raise ArithmeticError(("Gronwall", gain, defect))
    err = (init + defect) * gain
    J0 = [[TM(w.p, w.e0) for w in r] for r in J2]
    A0 = [[H * v for v in r] for r in J0]
    Y = tangent(A0)
    resnorm = 0
    for i in range(8):
        rowsum = 0
        for j in range(8):
            Dp = Y[i][j].p.derivative()
            ee = 0
            for k in range(8):
                a = A0[i][k]
                b = Y[k][j]
                prod = a.p * b.p
                ee += ceil((a.n + a.e) * b.e + a.e * b.n) + len(prod)
                Dp = Dp - prod // ONE
            rowsum += pn(Dp) + ee
        resnorm = max(resnorm, rowsum)
    start = 0
    for i in range(8):
        s0 = sum(abs(int(Y[i][j].p[0]) - ONE * int(i == j)) for j in range(8))
        start = max(start, s0)
    derr = (start + resnorm) * gain
    if stats is not None:
        stats["defect"] = max(stats.get("defect", 0), defect)
        stats["gain"] = max(stats.get("gain", 0), gain)
        stats["tube"] = max(stats.get("tube", 0), tube)
        stats["resnorm"] = max(stats.get("resnorm", 0), resnorm)
        stats["derr"] = max(stats.get("derr", 0), derr)
    return [TM(x.p, err) for x in P], [[TM(z.p, derr) for z in r] for r in Y], gain



def rownorm(A):
    return max(sum(x.bound() for x in r) for r in A)


def gronwall_gain(L):
    """Standard Gronwall factor exp(L) as an integer upper bound; L is a
    fixed-point integer in units of 1/ONE (L = ||h Df||_inf on the tube).

    (The pilot indep_3d.py used 1 << ceil(2L) = 2^(2L), which for the
    multi-orbit runs near close approach (L ~ 33, c ~ 0.043) inflates the
    tube bound past the chart denominators even for a perturbation bound of
    1e-24.  exp(L) is the textbook Gronwall factor for |y - P| on [0,1]:
    |y(z) - P(z)| <= (|y(0)-P(0)| + defect) * exp(L).)"""
    from decimal import Decimal, localcontext, ROUND_CEILING
    with localcontext() as ctx_:
        ctx_.prec = 80
        x = Decimal(L) / Decimal(ONE)
        return int(x.exp().to_integral_value(rounding=ROUND_CEILING))


def measure(A):
    return max(x.bound() for x in A)


def field_ball(y, fr_ball, mu_ball):
    return vector_generic(y, c_ball, fr_ball, mu_ball)


# ---------------------------------------------------------------------------
# fixed-grid helpers for the section box / Krawczyk
# ---------------------------------------------------------------------------
def interval_claim(pair):
    lo = Q(str(pair[0]))
    hi = Q(str(pair[1]))
    check(lo <= hi, "reversed interval")
    L = math.floor(lo * ONE)
    R = math.ceil(hi * ONE)
    return Ball((L + R) // 2, ceil(R - L, 2))


def centre_of_claim(pair):
    """Chosen grid point at the midpoint of the claimed centre interval."""
    lo = Q(str(pair[0]))
    hi = Q(str(pair[1]))
    check(lo <= hi, "reversed centre")
    return Ball(encode((lo + hi) / 2))


def enc(b):
    return [str(Q(b.m - b.e, ONE)), str(Q(b.m + b.e, ONE))]


def inside(a, b):
    return abs(a.m - b.m) + a.e < b.e


def mat(n, m, f):
    return [[f(i, j) for j in range(m)] for i in range(n)]


def eye(n):
    return mat(n, n, lambda i, j: one if i == j else zero)


def mv(M, x):
    return [sum((a * b for a, b in zip(r, x)), zero) for r in M]


def va(u, v):
    return [a + b for a, b in zip(u, v)]


def vs(u, v):
    return [a - b for a, b in zip(u, v)]


def mm_fast(a, b):
    cols = list(zip(*b))
    out = []
    for r in a:
        row = []
        for c in cols:
            m = 0
            e = 0
            for x, y in zip(r, c):
                xm = x.m
                ym = y.m
                m += xm * ym // ONE
                e += 1 + ceil(abs(xm) * y.e + x.e * (abs(ym) + y.e))
            row.append(Ball(m, e))
        out.append(row)
    return out


def invert(A):
    """Rational matrix C (fixed point values, radius 0) from the midpoints of A."""
    n = len(A)
    W = [[Q(x.m, ONE) for x in r] + [Q(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for k in range(n):
        i = max(range(k, n), key=lambda j: abs(W[j][k]))
        check(W[i][k] != 0, "singular derivative")
        W[k], W[i] = W[i], W[k]
        W[k] = [v / W[k][k] for v in W[k]]
        for j in range(n):
            if j != k:
                W[j] = [x - W[j][k] * y for x, y in zip(W[j], W[k])]
    return [[Ball(encode(v)) for v in r[n:]] for r in W]


def invert_ball_fast(A):
    n = len(A)
    W = [[(A[i][j].m, A[i][j].e) for j in range(n)]
         + [(ONE if i == j else 0, 0) for j in range(n)] for i in range(n)]
    for k in range(n):
        i = max(range(k, n), key=lambda j: abs(W[j][k][0]) - W[j][k][1])
        W[k], W[i] = W[i], W[k]
        pm, pe = W[k][k]
        check(abs(pm) > pe, "frame pivot")
        den = abs(pm) - pe
        rowk = []
        for m, e in W[k]:
            q = (ONE * m) // pm
            rowk.append((q, ceil(e * ONE + abs(q) * pe + abs(ONE * m - q * pm), den)))
        W[k] = rowk
        for j in range(n):
            if j != k:
                fm, fe = W[j][k]
                new = []
                for (xm, xe), (ym, ye) in zip(W[j], W[k]):
                    tm = fm * ym // ONE
                    te = 1 + ceil(abs(fm) * ye + fe * (abs(ym) + ye))
                    new.append((xm - tm, xe + te))
                W[j] = new
    return [[Ball(W[i][j + n][0], W[i][j + n][1]) for j in range(n)] for i in range(n)]


def supdate_fast(S, Ek):
    n = len(S)
    out = []
    for i in range(n):
        row = []
        Ei = Ek[i]
        for j in range(n):
            m = S[i][j].m + Ek[i][j].m
            e = S[i][j].e + Ek[i][j].e
            for l in range(n):
                x = Ei[l]
                y = S[l][j]
                m += x.m * y.m // ONE
                e += 1 + ceil(abs(x.m) * y.e + x.e * (abs(y.m) + y.e))
            row.append(Ball(m, e))
        out.append(row)
    return out


def sample(P, u):
    y = zero
    for c in reversed(P.p.coeffs()):
        y = y * u + Ball(int(c))
    return Ball(y.m, y.e + P.e)


# ---------------------------------------------------------------------------
# Section embedding (energy chart H = E on b = 0), S6 reversor (Ball)
# ---------------------------------------------------------------------------
def embed8_ball(v, frb, mub, Eb):
    """x6 = (a, c, Z, pa, pc, phi) -> y8 = (a, 0, c, pa, pb, pc, Z, phi), H = E."""
    a, c, Z, pa, pc, phi = v
    f1, f2, f3 = frb
    check(a.positive() and c.positive(), "chart")
    check((mub * mub - Z * Z).positive(), "sphere chart")
    mu12 = kball(MU12)
    mu3 = kball(MU3)
    c13 = kball(C13)
    c23 = kball(C23)
    r = (mub * mub - Z * Z).sqrt()
    co = phi.cos()
    si = phi.sin()
    M0 = r * (co * f1[0] + si * f2[0]) + Z * f3[0]
    M1 = r * (co * f1[1] + si * f2[1]) + Z * f3[1]
    M2 = r * (co * f1[2] + si * f2[2]) + Z * f3[2]
    a2 = a * a
    c2 = c * c
    I33 = mu12 * a2 + mu3 * c2
    u3 = M2 / I33
    u1 = M0 / (mu3 * c2)
    u2 = M1 / (mu12 * a2)
    Ekin = (M0 * u1 + M1 * u2 + M2 * u3) * c_ball(1, 2)
    A2 = (mu12 * a2 + mu3 * c2) / (mu3 * mu12 * a2)
    d13 = ((c13 * a) * (c13 * a) + c2).sqrt()
    d23 = ((c23 * a) * (c23 * a) + c2).sqrt()
    U = c_ball(1) / a + kball(M3) / d13 + kball(M3) / d23
    Qe = c_ball(2) * (Eb + U - Ekin) - pa * pa / mu12 - pc * pc / mu3
    check(Qe.positive(), "energy radicand")
    pi2 = (Qe / A2).sqrt()
    pb = pi2 - mu3 * c * u3
    return [a, Ball(0), c, pa, pb, pc, Z, phi]


def grad_H8_ball(y8, frb, mub):
    one_b = c_ball(1)
    zero_b = one_b - one_b
    jets = [Jet(y8[i], [one_b if i == j else zero_b for j in range(8)]) for i in range(8)]
    H = H8_generic(jets, c_ball, frb, mub)
    return H.g


def embed_deriv(v, frb, mub, Eb):
    """8 x 6 derivative d embed / d v (DPb row by implicit differentiation of
    H8(embed(v)) = E: d(pb)/dv_i = -g[ids[i]] / g[4], g = grad_y H8)."""
    y = embed8_ball(v, frb, mub, Eb)
    g = grad_H8_ball(y, frb, mub)
    dpb = [-g[IDS[i]] / g[4] for i in range(6)]
    E = [[Ball(0) for _ in range(6)] for _ in range(8)]
    for i in range(6):
        E[IDS[i]][i] = Ball(ONE)
        E[4][i] = dpb[i]
    return E


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def S6_ball(x6, frb, mub, L0, Eb):
    """Independent interval evaluation of the reversor
    S6 = pi6 o S o E, S = (time reversal) o R_z(pi) o (1<->2) on the 12D
    Jacobi state (masses 1,1,1), minimal rotation M -> L0."""
    f1, f2, f3 = frb
    y8 = embed8_ball(x6, frb, mub, Eb)
    a, b, c, pa, pb, pc, Z, phi = y8
    mu12 = kball(MU12)
    mu3 = kball(MU3)
    r = (mub * mub - Z * Z).sqrt()
    co = phi.cos()
    si = phi.sin()
    M = [r * (co * f1[i] + si * f2[i]) + Z * f3[i] for i in range(3)]
    a2, b2, c2 = a * a, b * b, c * c
    I33 = mu12 * a2 + mu3 * (b2 + c2)
    det = mu12 * mu3 * a2 * c2
    u1 = ((mu12 * a2 + mu3 * b2) * M[0] + mu3 * b * c * M[1]) / det
    u2 = (mu3 * b * c * M[0] + mu3 * c2 * M[1]) / det
    u3 = M[2] / I33
    beta2 = -mu3 * c
    beta3 = mu3 * b
    pi2 = pb - beta2 * u3
    pi3 = pc - beta3 * u3
    G22 = mu3 - mu3 * mu3 * c2 / I33
    G33 = mu3 - mu3 * mu3 * b2 / I33
    G23 = mu3 * mu3 * b * c / I33
    detG = G22 * G33 - G23 * G23
    qd = [pa / mu12, (G33 * pi2 - G23 * pi3) / detG, (-G23 * pi2 + G22 * pi3) / detG]
    bq = beta2 * qd[1] + beta3 * qd[2]
    om = [u1, u2, u3 - bq / I33]
    xb = [a, b, zero]
    yb = [b, c, zero]
    wx = _cross(om, xb)
    wy = _cross(om, yb)
    xdb = [qd[0] + wx[0], wx[1], wx[2]]
    ydb = [qd[1] + wy[0], qd[2] + wy[1], wy[2]]
    uu = [M[i] / mub for i in range(3)]
    vv = [L0[i] / mub for i in range(3)]
    w = _cross(uu, vv)
    cs = _dot(uu, vv)
    ww = _dot(w, w)
    den1 = c_ball(1) + cs
    R = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            hx = zero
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
            R[i][j] = (c_ball(1) if i == j else zero) + hx + (w[i] * w[j] - (ww if i == j else zero)) / den1
    x = [sum((R[i][j] * xb[j] for j in range(3)), zero) for i in range(3)]
    y = [sum((R[i][j] * yb[j] for j in range(3)), zero) for i in range(3)]
    xd = [sum((R[i][j] * xdb[j] for j in range(3)), zero) for i in range(3)]
    yd = [sum((R[i][j] * ydb[j] for j in range(3)), zero) for i in range(3)]
    c13 = kball(C13)
    c23 = kball(C23)
    m3M = kball(M3M)
    m12M = kball(M12M)
    r1 = [c13 * x[i] - m3M * y[i] for i in range(3)]
    r2 = [-c23 * x[i] - m3M * y[i] for i in range(3)]
    r3 = [m12M * y[i] for i in range(3)]
    v1 = [c13 * xd[i] - m3M * yd[i] for i in range(3)]
    v2 = [-c23 * xd[i] - m3M * yd[i] for i in range(3)]
    v3 = [m12M * yd[i] for i in range(3)]
    Rz = lambda arr: [-arr[0], -arr[1], arr[2]]
    r1n, r2n, r3n = Rz(r2), Rz(r1), Rz(r3)
    v1n = [-t for t in Rz(v2)]
    v2n = [-t for t in Rz(v1)]
    v3n = [-t for t in Rz(v3)]
    half = c_ball(1, 2)
    x2 = [r1n[i] - r2n[i] for i in range(3)]
    y2 = [r3n[i] - half * (r1n[i] + r2n[i]) for i in range(3)]
    xd2 = [v1n[i] - v2n[i] for i in range(3)]
    yd2 = [v3n[i] - half * (v1n[i] + v2n[i]) for i in range(3)]
    aa = _dot(x2, x2).sqrt()
    e1 = [x2[i] / aa for i in range(3)]
    bb = _dot(x2, y2) / aa
    yp = [y2[i] - bb * e1[i] for i in range(3)]
    cc = _dot(yp, yp).sqrt()
    e2 = [yp[i] / cc for i in range(3)]
    e3 = _cross(e1, e2)
    u_ = [_dot(xd2, e1), _dot(xd2, e2), _dot(xd2, e3)]
    w_ = [_dot(yd2, e1), _dot(yd2, e2), _dot(yd2, e3)]
    p2 = [mu12 * u_[0], mu3 * w_[0], mu3 * w_[1]]
    M2n = [mu3 * cc * w_[2],
           -mu12 * aa * u_[2] - mu3 * bb * w_[2],
           mu12 * aa * u_[1] + mu3 * (bb * w_[1] - cc * w_[0])]
    Z2 = _dot(M2n, f3)
    phi2 = atan2_ball(_dot(M2n, f2), _dot(M2n, f1))
    return [aa, cc, Z2, p2[0], p2[2], phi2]


# ---------------------------------------------------------------------------
# step job (worker entry point) and resumable sharded cache
# ---------------------------------------------------------------------------
def step(job):
    idx, p, h, eps, fr_bytes = job
    fr_ball, fr_arb, fr_tm2, mu_ball, mu_arb, mu_tm2 = _FR_CONST
    stats = {}
    P, Y, gain = path(p, h, eps, fr_tm2, mu_tm2, fr_arb, mu_arb, stats)
    z = P[SEC].tube()
    pad = gain * eps
    z = Ball(z.m, z.e + pad)
    end = P[SEC].at1()
    end = Ball(end.m, end.e + pad)
    sg = 1 if end.positive() else -1 if end.negative() else 0
    check(sg != 0, ("endpoint", idx))
    event = 0
    if not (z.negative() or z.positive()):
        box = [x.tube() for x in P]
        f = field_ball([Ball(x.m, x.e + pad) for x in box], fr_ball, mu_ball)[SEC]
        check(f.positive() or f.negative(), ("unresolved crossing", idx))
        event = 1 if f.positive() else -1
    tail = max(x.e for x in P)
    return [x.at1() for x in P], [[x.at1() for x in r] for r in Y], sg, event, gain, tail, \
        stats.get("defect", 0), stats.get("tube", 0)


_FR_CONST = None
_FOLDER = None


def init_worker(folder=None):
    global _FR_CONST, _FOLDER
    _FOLDER = Path(folder) if folder else Path(__file__).resolve().parent
    ctx.prec = BITS
    ctx.cap = ORDER
    fr = load_frame(_FOLDER)
    f1, f2, f3, mu, E, L0, T = frame_balls(fr)
    fr_ball = (f1, f2, f3)
    fr_arb = ([ball_to_arb(x) for x in f1], [ball_to_arb(x) for x in f2], [ball_to_arb(x) for x in f3])
    fr_tm2 = ([cball_tm2(x) for x in f1], [cball_tm2(x) for x in f2], [cball_tm2(x) for x in f3])
    mu_arb = ball_to_arb(mu)
    mu_tm2 = cball_tm2(mu)
    _FR_CONST = (fr_ball, fr_arb, fr_tm2, mu, mu_arb, mu_tm2)


def make_fr_const(folder=None):
    init_worker(folder)
    return _FR_CONST


def pack(r):
    state, Y, sg, event, gain, tail, defect, tube = r
    return [[x.m, x.e] for x in state], [[[x.m, x.e] for x in row] for row in Y], sg, event, gain, tail, defect, tube


def unpack(d):
    state, Y, sg, event, gain, tail, defect, tube = d
    return [Ball(*x) for x in state], [[Ball(*x) for x in row] for row in Y], sg, event, gain, tail, defect, tube


def plan_name(folder):
    if PLAN_FILE is not None:
        return Path(PLAN_FILE)
    p = folder / "plan.json"
    return p if p.exists() else folder / "plan8d.json"


def inputs(folder=None):
    folder = Path(folder or Path(__file__).resolve().parent)
    plan = json.loads(plan_name(folder).read_text())
    states = [list(map(dyadic, s[0])) for s in plan["steps"]] + [list(map(dyadic, plan["end"]))]
    times = [dyadic(s[1]) for s in plan["steps"]]
    return states, times, plan


SHARD = 1000


def shard_path(k, folder):
    return folder / f"indep3d.p{k}.jsonl"


def make_header(eps, folder):
    raw = plan_name(folder).read_bytes()
    return [hashlib.sha256(raw).hexdigest(), BITS, ORDER, str(Q(eps, ONE)), "indep3d-3-multi"]


def scan(header, folder):
    done, k = 0, 0
    while True:
        path = shard_path(k, folder)
        if not path.exists():
            return done, k, 0
        lines = path.read_text().splitlines()
        if not lines or json.loads(lines[0]) != header:
            j = k
            while shard_path(j, folder).exists():
                shard_path(j, folder).unlink()
                j += 1
            return done, k, 0
        good = 0
        for line in lines[1:]:
            try:
                json.loads(line)
                good += 1
            except Exception:
                break
        if good < len(lines) - 1 or good < SHARD:
            keep = [json.dumps(header)] + lines[1:good + 1]
            path.write_text("".join(x + "\n" for x in keep))
            return done + good, k, good
        done += good
        k += 1


def generate(workers=2, eps=None, budget=None, folder=None):
    folder = Path(folder or Path(__file__).resolve().parent)
    states, times, plan = inputs(folder)
    eps = eps if eps is not None else ceil(ONE, 10 ** 27)
    header = make_header(eps, folder)
    done, k, in_shard = scan(header, folder)
    if done:
        print("resume after", done, "cached steps", f"(shard {k}, {in_shard} lines)", flush=True)
    todo = [(i, states[i], times[i], eps, None) for i in range(done, len(times))]
    if not todo:
        print("generate complete", done, flush=True)
        return
    f = None
    if in_shard:
        f = open(shard_path(k, folder), "a")
    begin = time.perf_counter()
    with multiprocessing.Pool(workers, initializer=init_worker, initargs=(str(folder),)) as pool:
        it = pool.imap(step, todo, 1)
        for j, res in enumerate(it, done + 1):
            if f is None:
                if in_shard == 0:
                    with open(shard_path(k, folder), "w") as h:
                        h.write(json.dumps(header) + "\n")
                f = open(shard_path(k, folder), "a")
            f.write(json.dumps(pack(res)) + "\n")
            f.flush()
            in_shard += 1
            if in_shard >= SHARD:
                f.close()
                f = None
                k += 1
                in_shard = 0
            if j % 25 == 0:
                print("step", j, len(times), round(time.perf_counter() - begin, 1), flush=True)
            if budget is not None and time.perf_counter() - begin > budget:
                print("budget reached at step", j, flush=True)
                pool.terminate()
                break
    if f is not None:
        f.close()
    print("generate chunk done", flush=True)


def load_results(folder, header):
    out = []
    k = 0
    while shard_path(k, folder).exists():
        lines = shard_path(k, folder).read_text().splitlines()
        check(lines and json.loads(lines[0]) == header, "shard provenance")
        for line in lines[1:]:
            out.append(unpack(json.loads(line)))
        k += 1
    return out


# ---------------------------------------------------------------------------
# Proof: chain, crossings, Krawczyk, T/2 S-fixed box, reversor, period
# ---------------------------------------------------------------------------
def selftest(fr, states):
    """Two independent expressions of the 8D chart field must agree:
    field_value_jet = J_can grad H8 (canonical Hamiltonian bracket) versus
    vector_generic = explicit qdot = G^-1 pi, pdot = -dH/dq (3-variable AD),
    Mdot = M x (dH/dM).  Also the initial state is on H = E and |M| = mu."""
    fr_ball, fr_arb, fr_tm2, mu_ball, mu_arb, mu_tm2 = _FR_CONST
    out = []
    for idx in (0, len(states) // 2, len(states) - 1):
        y = [Ball(x) for x in states[idx]]
        f1 = vector_generic(y, c_ball, fr_ball, mu_ball)
        f2 = field_value_jet(y, c_ball, fr_ball, mu_ball)
        d = [abs(a.m - b.m) - (a.e + b.e) for a, b in zip(f1, f2)]
        check(max(d) <= 0, ("field selftest", idx, max(d)))
        out.append(float(max(abs(a.m - b.m) for a, b in zip(f1, f2)) / ONE))
    y = [Ball(x) for x in states[0]]
    g = field_value_jet(y, c_ball, fr_ball, mu_ball)
    check(all(x.e < ONE for x in g), "field point enclosure")
    return dict(field_expr_maxabs_float=max(out))


def prove(results, width, fr, jet, plan, folder, eps=None):
    states, times, _ = inputs(folder)
    eps = eps if eps is not None else width
    check(len(results) == len(times), "unsupported input")
    fr_ball, fr_arb, fr_tm2, mu_ball, mu_arb, mu_tm2 = _FR_CONST
    f1, f2, f3, mu, E_ball, L0, T_ball = frame_balls(fr)
    frb = fr_ball
    Eb = E_ball
    mub = mu_ball
    selftest_info = selftest(fr, states)["field_expr_maxabs_float"]

    centre = [centre_of_claim(v) for v in jet["centre"]]
    box = [interval_claim(v) for v in jet["X"]]
    check(all(inside(a, b) for a, b in zip(centre, box)), "centre")
    check(all(Q(enc(v)[0]) == Q(w[0]) and Q(enc(v)[1]) == Q(w[1])
              for v, w in zip(box, jet["X"])), "box on grid")
    r_box = min(b.e for b in box)
    check(all(abs(b.e - r_box) <= r_box // 10 ** 6 for b in box), "box radius")
    expected = len(jet["crossings"])
    nf_shift = int(jet.get("shift_final_n", 2))
    nh_shift = int(jet.get("shift_half_n", 1))
    ref = [[Ball(x) for x in st] for st in states]   # plan proposals, fixed-grid units
    I8 = eye(8)
    I6 = eye(6)
    zero_b = Ball(0)

    def embed(v):
        return embed8_ball(v, frb, mub, Eb)

    E0 = embed_deriv(box, frb, mub, Eb)
    B = embed(box)
    init = vs(B, ref[0])
    W = I8
    S = [[zero_b for _ in range(8)] for _ in range(8)]
    mc = [zero_b] * 8
    uc = [zero_b] * 8
    crossings = 0
    prev = 0
    peak = 0
    cross_list = []
    t = 0    # T/2 window from the published period enclosure (frame8d T)
    Tlo = T_ball.m - T_ball.e
    Thi = T_ball.m + T_ball.e
    half_snap = None
    max_tail = 0
    max_defect = 0
    max_gain = 0
    max_tube = 0
    _tloop = time.perf_counter()
    for k, (state, Y, sg, event, gain, tail, defect, tube) in enumerate(results):
        if os.environ.get("INDEP_DEBUG") and k % 100 == 0:
            print("[dbg loop]", k, "t=%.1f" % (time.perf_counter() - _tloop), flush=True)
        max_tail = max(max_tail, tail)
        max_defect = max(max_defect, defect)
        max_gain = max(max_gain, gain)
        max_tube = max(max_tube, tube)
        off = va(mc, mv(W, va(uc, mv([[I8[i][j] + S[i][j] for j in range(8)] for i in range(8)], init))))
        moff = measure(off)
        peak = max(peak, moff)
        if os.environ.get("INDEP_DEBUG") and k in (0, 80, 1139, 300, 617, len(results) - 1):
            print("[dbg chain]", k, "moff", moff / ONE, "mc", measure(mc) / ONE,
                  "W", rownorm(W) / ONE, "uc", measure(uc) / ONE,
                  "Wuc", measure(mv(W, uc)) / ONE, flush=True)
        check(moff <= width, ("chain", k, moff / ONE))
        check(moff <= eps, ("chain eps", k, moff / ONE))
        h = times[k]
        if k == 0:
            check(sg == event == 1, "initial crossing")
        elif sg != prev:
            check(event == sg, "crossing")
            crossings += 1
            cross_list.append([str(Q(t, ONE)), str(Q(t + h, ONE))])
            if half_snap is None and 2 * t <= Thi and 2 * (t + h) >= Tlo:
                half_snap = dict(k=k, h=h, p=list(states[k]), W=W, S=S, mc=list(mc), uc=list(uc), t=t)
        prev = sg
        V = mm_fast(Y, W)
        Wn = [[Ball(q.m) for q in row] for row in V]
        Dm = mat(8, 8, lambda i, j: V[i][j] - Wn[i][j])
        Bm = invert_ball_fast(Wn)
        Ek = mm_fast(Bm, Dm)
        S = supdate_fast(S, Ek)
        wv = va(mv(Y, mc), vs(state, ref[k + 1]))
        pm = [Ball(q.m) for q in wv]
        rv = vs(wv, pm)
        uc = va(uc, mv(Bm, va(mv(Dm, uc), rv)))
        mc = pm
        W = Wn
        t += h
    check(crossings + 1 == expected, ("crossing count", crossings + 1, expected))
    check(prev < 0, "last crossing direction")
    IS = [[I8[i][j] + S[i][j] for j in range(8)] for i in range(8)]
    J = mm_fast(W, IS)
    Etot = mm_fast(J, E0)
    h_last = ceil(ONE, 5 * 10 ** 11)
    path0, tan, gain_last = path(states[-1], h_last, eps, fr_tm2, mu_tm2, fr_arb, mu_arb)
    unit = Ball(ONE // 2, ONE // 2)

    def land(v):
        wv = va(mc, mv(W, va(uc, mv(IS, vs(embed(v), ref[0])))))
        check(measure(wv) <= eps, "final link")

        def at(tt):
            Yt = [[sample(p, tt) for p in row] for row in tan]
            return va([sample(p, tt) for p in path0], mv(Yt, wv)), Yt

        s0 = at(zero)[0][SEC]
        s1 = at(one)[0][SEC]
        check(s0.negative() and s1.positive(), "last bracket")
        speed = field_ball(at(unit)[0], frb, mub)[SEC]
        check(speed.positive(), "last derivative")
        z = unit
        for _ in range(8):
            mid = Ball(z.m)
            z = mid - at(mid)[0][SEC] / (Ball(h_last) * speed)
            check(inside(z, unit), "event Newton")
        uq, Yt = at(z)
        rate = field_ball(uq, frb, mub)
        check(abs(uq[SEC].m) <= uq[SEC].e and rate[SEC].positive(), "event solution")
        Btan = mm_fast(Yt, Etot)
        L = [[Btan[IDS[i]][j] - rate[IDS[i]] * Btan[SEC][j] / rate[SEC] for j in range(6)]
             for i in range(6)]
        return [uq[i] for i in IDS], L, Ball(t) + Ball(h_last) * z

    def krawczyk6(DP, Fv, label):
        G = mat(6, 6, lambda i, j: DP[i][j] - I6[i][j])
        Cm = invert(G)
        Am = mm_fast(Cm, G)
        defect = mat(6, 6, lambda i, j: I6[i][j] - Am[i][j])
        K = va(vs(centre, mv(Cm, Fv)), mv(defect, vs(box, centre)))
        ok = rownorm(defect) < ONE and all(inside(a, b) for a, b in zip(K, box))
        krat = max(Q((K[i] - centre[i]).bound(), box[i].e) for i in range(6))
        return dict(K=K, C=Cm, defect=defect, G=G,
                    defect_norm=rownorm(defect), dphi_norm=rownorm(G),
                    c_norm=rownorm(Cm), k_ratio=krat,
                    k_dist=measure(vs(K, centre)), ok=ok)

    _, DP, _ = land(box)
    Fv = vs(land(centre)[0], centre)
    old = ctx.prec
    ctx.prec = BITS + 64
    try:
        two_pi = _from_arb(arb.pi() * 2)
    finally:
        ctx.prec = old
    Fv[5] = Fv[5] - nf_shift * two_pi      # phi shift in turns of 2*pi (jet: shift_final_n)
    fin = krawczyk6(DP, Fv, "final")
    if os.environ.get("INDEP_DEBUG"):
        print("[dbg] peak", peak / ONE, "F", [float(x.m / ONE) for x in Fv],
              "Frad", [x.e / ONE for x in Fv], "c_norm", fin["c_norm"] / ONE,
              "dphi_norm", fin["dphi_norm"] / ONE, "defect_norm", fin["defect_norm"] / ONE,
              "K_ratio", float(fin["k_ratio"]), flush=True)
        print("[dbg] G radii", [[x.e / ONE for x in row] for row in fin["G"]], flush=True)
        print("[dbg] lc radius at centre", measure([embed(centre)[i] for i in range(8)]) / ONE, flush=True)
    check(fin["ok"], ("Krawczyk", float(fin["k_ratio"]), fin["defect_norm"] / ONE))
    K = fin["K"]
    S6K = S6_ball(K, frb, mub, L0, Eb)
    s6_ok = all(inside(s, b) for s, b in zip(S6K, box))
    if os.environ.get("INDEP_DEBUG"):
        print("[dbg] S6K ratios", [(abs(S6K[i].m - centre[i].m) + S6K[i].e) / box[i].e
                                    for i in range(6)], flush=True)
        print("[dbg] K ratios", [(K[i] - centre[i]).bound() / box[i].e for i in range(6)], flush=True)
    check(s6_ok, "reversor S6(K) not in X")
    period = land(K)[2]
    pl, pu = Q(str(jet["period"][0])), Q(str(jet["period"][1]))
    p_lo, p_hi = Q(enc(period)[0]), Q(enc(period)[1])
    check(p_lo <= p_hi, "period order")
    check(pl <= p_lo <= p_hi <= pu, ("period in claim", str(p_lo), str(p_hi)))
    check(pl <= Q(Tlo, ONE) and Q(Thi, ONE) <= pu, "T in claim")

    # ---------- T/2 S-fixed companion box ----------
    half = None
    if half_snap is not None:
        kh = half_snap["k"]
        hk = half_snap["h"]
        Wh, Sh, mch, uch = half_snap["W"], half_snap["S"], half_snap["mc"], half_snap["uc"]
        ISH = [[I8[i][j] + Sh[i][j] for j in range(8)] for i in range(8)]
        Eh = mm_fast(mm_fast(Wh, ISH), E0)
        path0h, tanh, _ = path(half_snap["p"], hk, eps, fr_tm2, mu_tm2, fr_arb, mu_arb)

        def land_half(v):
            wv = va(mch, mv(Wh, va(uch, mv(ISH, vs(embed(v), ref[0])))))
            check(measure(wv) <= eps, "half link")

            def ath(tt):
                Yt = [[sample(p, tt) for p in row] for row in tanh]
                return va([sample(p, tt) for p in path0h], mv(Yt, wv)), Yt

            a0 = ath(zero)[0][SEC]
            a1 = ath(one)[0][SEC]
            check((a0.negative() and a1.positive()) or (a0.positive() and a1.negative()),
                  "half bracket")
            speed = field_ball(ath(unit)[0], frb, mub)[SEC]
            check(speed.positive() or speed.negative(), "half derivative")
            z = unit
            for _ in range(8):
                mid = Ball(z.m)
                z = mid - ath(mid)[0][SEC] / (Ball(hk) * speed)
                check(inside(z, unit), "half event Newton")
            uq, Yt = ath(z)
            rate = field_ball(uq, frb, mub)
            check(abs(uq[SEC].m) <= uq[SEC].e, "half event solution")
            check(rate[SEC].positive() or rate[SEC].negative(), "half rate")
            Btan = mm_fast(Yt, Eh)
            L = [[Btan[IDS[i]][j] - rate[IDS[i]] * Btan[SEC][j] / rate[SEC] for j in range(6)]
                 for i in range(6)]
            return [uq[i] for i in IDS], L, Ball(half_snap["t"]) + Ball(hk) * z, z

        _, DPh, _, _ = land_half(box)
        ch, Lph, per_h, zh = land_half(centre)
        Fh = vs(ch, centre)
        Fh[5] = Fh[5] - nh_shift * two_pi
        hkres = krawczyk6(DPh, Fh, "half")
        Kh = hkres["K"]
        hok = hkres["ok"]
        S6Kh = S6_ball(Kh, frb, mub, L0, Eb)
        h_s6_ok = all(inside(s, b) for s, b in zip(S6Kh, box))
        half = dict(
            step=kh,
            time_bracket=[str(Q(half_snap["t"], ONE)), str(Q(half_snap["t"] + hk, ONE))],
            tau=str(Q((Ball(hk) * zh).m, ONE)),
            tau_unit=str(Q(zh.m, ONE)),
            K=[enc(x) for x in Kh],
            CF=[enc(x) for x in mv(hkres["C"], Fh)],
            F=[enc(x) for x in Fh],
            defect=[[enc(x) for x in row] for row in hkres["defect"]],
            defect_norm=str(Q(hkres["defect_norm"], ONE)),
            defect_norm_float=float(Q(hkres["defect_norm"], ONE)),
            dphi_minus_I_norm=str(Q(hkres["dphi_norm"], ONE)),
            dphi_minus_I_norm_float=float(Q(hkres["dphi_norm"], ONE)),
            K_ratio=str(hkres["k_ratio"]),
            K_ratio_float=float(hkres["k_ratio"]),
            K_distance=str(Q(hkres["k_dist"], ONE)),
            K_distance_float=float(Q(hkres["k_dist"], ONE)),
            C_norm=str(Q(hkres["c_norm"], ONE)),
            K_inside=bool(all(inside(a, b) for a, b in zip(Kh, box))),
            S6K_inside=bool(h_s6_ok),
            S6K=[enc(x) for x in S6Kh],
            ok=bool(hok and h_s6_ok),
        )
        check(hok, ("half Krawczyk", float(hkres["k_ratio"]), hkres["defect_norm"] / ONE))
        check(h_s6_ok, "half reversor S6(K) not in X")
    check(half is not None, "T/2 S-fixed snapshot missing")

    # ---------- result record ----------
    def frac_str(v):
        return str(Q(v, ONE))

    idx_ = getattr(fr, "idx", None)
    m3v = getattr(fr, "m3", None) or "1"
    label = f"O{idx_}({m3v})" if idx_ is not None else "O9(1.0)"
    m3float = float(Q(m3v))
    m3out = int(m3float) if m3float == int(m3float) else m3float
    res = dict(
        row=label,
        orbit=f"3D three-body {label} (Li & Liao 2025), m1=m2=1, m3={m3v}, mu=|L|={float(Q(mu.m, ONE)):.17g}",
        masses=[1, 1, m3out],
        m3=m3v,
        driver="three-body-kam/expansion_3d_unequal/three_d_c_engine/indep_3d_multi.py"
               " (generalized from three_d_pilot/indep_3d.py)",
        verdict="PASS",
        bits=BITS,
        order=ORDER,
        tangent_degree=D,
        contraction=float(Q(fin["defect_norm"], ONE)),
        shift_final_n=nf_shift,
        shift_half_n=nh_shift,
        verifier_version="v2-3d-multi-2026-12-20 (arbitrary rational m3, phi shift from jet, "
                         "box radius from X = centre +- r, configurable chain width, "
                         f"ORDER={ORDER}, standard Gronwall factor exp(L); "
                         "235-bit fixed point, integer Taylor models)",
        scope="independent stage-1 existence/period check: 8D chart chain, crossings, "
              "6D Krawczyk (DPhi-I, K/r, K in X), T/2 S-fixed box, S6(K) in X, period",
        arithmetic=f"{BITS}-bit fixed point integers, integer Taylor models, "
                   f"ORDER={ORDER}, tangent degree D={D}, Gronwall, re-centred 8D frame chain",
        steps=len(results),
        crossings=crossings + 1,
        crossing_count_internal=crossings,
        crossings_time_brackets=cross_list + [enc(period)],
        expected_crossings=expected,
        chain_tolerance=frac_str(eps),
        chain_width_claim=frac_str(width),
        chain_tolerance_float=float(Q(eps, ONE)),
        chain_width_claim_float=float(Q(width, ONE)),
        peak_deviation=frac_str(peak),
        peak_deviation_float=float(Q(peak, ONE)),
        time_tail_max=frac_str(max_tail),
        time_tail_max_float=float(Q(max_tail, ONE)),
        defect_max=frac_str(max_defect),
        defect_max_float=float(Q(max_defect, ONE)),
        gain_max=int(max_gain),
        tube_max=frac_str(max_tube),
        box_radius=frac_str(r_box),
        centre=[enc(x) for x in centre],
        X=[enc(x) for x in box],
        K=[enc(x) for x in K],
        CF=[enc(x) for x in mv(fin["C"], Fv)],
        F=[enc(x) for x in Fv],
        defect=[[enc(x) for x in row] for row in fin["defect"]],
        G_DPhi_minus_I=[[enc(x) for x in row] for row in fin["G"]],
        DPhi_minus_I_norm=frac_str(fin["dphi_norm"]),
        DPhi_minus_I_norm_float=float(Q(fin["dphi_norm"], ONE)),
        defect_norm=frac_str(fin["defect_norm"]),
        defect_norm_float=float(Q(fin["defect_norm"], ONE)),
        K_ratio=str(fin["k_ratio"]) + "/r",
        K_ratio_float=float(fin["k_ratio"]),
        K_distance=frac_str(fin["k_dist"]),
        K_distance_float=float(Q(fin["k_dist"], ONE)),
        C_norm=frac_str(fin["c_norm"]),
        K_inside=True,
        S6K_inside=True,
        S6K=[enc(x) for x in S6K],
        period=enc(period),
        period_inside_claim=True,
        period_claim=[str(jet["period"][0]), str(jet["period"][1])],
        half=half,
        half_claim=dict(step=jet["half"].get("step"),
                        K_ratio_float=jet["half"].get("K_ratio_float"),
                        norm_float=jet["half"].get("norm_float"),
                        K_inside=jet["half"].get("K_inside"),
                        S6K_inside=jet["half"].get("S6K_inside")),
        claim_certificate=dict(K_ratio_float=jet.get("K_ratio_float"),
                               norm_float=jet.get("norm_float"),
                               max_link=jet.get("max_link"),
                               time_tail_max=jet.get("time_tail_max")),
        selftest=dict(field_expr_maxabs_float=selftest_info,
                      note="max |field_value_jet - vector_generic| over 3 orbit states; two independent "
                           "field expressions (canonical grad H8 vs explicit Poisson field)"),
    )
    return res


def parse_tol(s):
    f = Q(str(s))
    return ceil(f.numerator * ONE, f.denominator)


def main():
    global ORDER, D, PLAN_FILE
    begin = time.perf_counter()
    argv = sys.argv[1:]
    folder = Path(__file__).resolve().parent
    workers = 1
    if argv and not argv[0].startswith("-"):
        workers = int(argv.pop(0))
    if "--order" in argv:
        i = argv.index("--order")
        ORDER = int(argv[i + 1])
        D = ORDER - 1
        del argv[i: i + 2]
    if "--dir" in argv:
        i = argv.index("--dir")
        folder = Path(argv[i + 1])
        if not folder.is_absolute():
            folder = (Path(__file__).resolve().parent / folder).resolve()
        del argv[i: i + 2]
    width = parse_tol("1e-27")
    if "--width" in argv:
        i = argv.index("--width")
        width = parse_tol(argv[i + 1])
        del argv[i: i + 2]
    eps = width
    if "--eps" in argv:
        i = argv.index("--eps")
        eps = parse_tol(argv[i + 1])
        del argv[i: i + 2]
    budget = None
    if "--budget" in argv:
        i = argv.index("--budget")
        budget = float(argv[i + 1])
        del argv[i: i + 2]
    jet_file = None
    if "--jet" in argv:
        i = argv.index("--jet")
        jet_file = Path(argv[i + 1])
        del argv[i: i + 2]
    over_f = None
    if "--shift-final" in argv:
        i = argv.index("--shift-final")
        over_f = int(argv[i + 1])
        del argv[i: i + 2]
    over_h = None
    if "--shift-half" in argv:
        i = argv.index("--shift-half")
        over_h = int(argv[i + 1])
        del argv[i: i + 2]
    if "--plan" in argv:
        i = argv.index("--plan")
        pf = Path(argv[i + 1])
        PLAN_FILE = pf if pf.is_absolute() else (Path(__file__).resolve().parent / pf).resolve()
        del argv[i: i + 2]
    ctx.prec = BITS
    ctx.cap = ORDER
    fr = load_frame(folder)
    init_worker(str(folder))
    if jet_file is None:
        cand = folder / f"jet_{folder.name}.json"
        jet_file = cand if cand.exists() else folder / "jet8d.json"
    jet = json.loads(jet_file.read_text())
    if over_f is not None:
        jet["shift_final_n"] = over_f
    if over_h is not None:
        jet["shift_half_n"] = over_h
    states, times, _ = inputs(folder)
    header = make_header(eps, folder)
    generate(workers, eps, budget, folder)
    results = load_results(folder, header)
    if len(results) < len(times):
        print("incomplete:", len(results), "/", len(times), flush=True)
        raise SystemExit(3)
    check(len(results) == len(times), "step count")
    t0 = time.perf_counter()
    res = prove(results, width, fr, jet, None, folder, eps=eps)
    res["seconds_prove"] = time.perf_counter() - t0
    res["seconds_total"] = time.perf_counter() - begin
    res["workers"] = workers
    res["jet_file"] = jet_file.name
    res["plan_file"] = plan_name(folder).name
    res["python"] = sys.version.split()[0]
    import flint
    res["flint"] = flint.__version__
    res["backend"] = flint.__FLINT_VERSION__
    (folder / "independent1.json").write_text(json.dumps(res, indent=1))
    print("Independent 3D", res["row"], "stage-1 check passed:", res["steps"], "steps,", res["crossings"], "crossings,",
          "K/r", res["K_ratio_float"], "DPhi-I", res["DPhi_minus_I_norm_float"],
          "half K/r", res["half"]["K_ratio_float"] if res["half"] else None,
          "peak", res["peak_deviation_float"], "seconds", round(res["seconds_total"], 1), flush=True)


if __name__ == "__main__":
    main()
