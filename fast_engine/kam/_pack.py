"""Packed ball encoding shared by the C core and the cache.

A ball is stored as ``((mid_man, mid_exp), (rad_man, rad_exp))``: the exact dyadic
mantissa/exponent pairs of a python-flint ``arb``, which is what
``kam.local.ballpack`` writes into the cache and ``kam.local.unpack`` reads back.
The fast engine only uses this form at the boundary of a C call (plan entries,
time step, box widths) and for the disposable step cache.
"""
from flint import arb, acb


def pack(x):
    return (tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))


def unpack(t):
    return arb(tuple(t[0])) + arb(0, arb(tuple(t[1])))


def pack_acb(z):
    return (pack(z.real), pack(z.imag))


def unpack_acb(t):
    return acb(unpack(t[0]), unpack(t[1]))
