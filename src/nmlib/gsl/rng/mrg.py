"""Translated from rng/mrg.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _ps
from .._types import gsl_rng_type

class mrg_state_t(_Struct):
    __slots__ = ('x1', 'x2', 'x3', 'x4', 'x5')

    def __init__(self, x1=0, x2=0, x3=0, x4=0, x5=0):
        self.x1 = x1
        self.x2 = x2
        self.x3 = x3
        self.x4 = x4
        self.x5 = x5

    def copy(self):
        return mrg_state_t(self.x1, self.x2, self.x3, self.x4, self.x5)
m = 2147483647
a1 = 107374182
q1 = 20
r1 = 7
a5 = 104480
q5 = 20554
r5 = 1727

def mrg_get(vstate):
    state = _ps(vstate, mrg_state_t)
    h5 = _idiv(state.x5, q5)
    p5 = a5 * (state.x5 - h5 * q5) - h5 * r5
    if p5 > 0:
        p5 -= m
    h1 = _idiv(state.x1, q1)
    p1 = a1 * (state.x1 - h1 * q1) - h1 * r1
    if p1 < 0:
        p1 += m
    state.x5 = state.x4
    state.x4 = state.x3
    state.x3 = state.x2
    state.x2 = state.x1
    state.x1 = p1 + p5
    if state.x1 < 0:
        state.x1 += m
    return state.x1 & 18446744073709551615

def mrg_get_double(vstate):
    return mrg_get(vstate) / 2147483647.0

def mrg_set(vstate, s):
    state = _ps(vstate, mrg_state_t)
    if s == 0:
        s = 1
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x1 = _i64(s % (m & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x2 = _i64(s % (m & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x3 = _i64(s % (m & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x4 = _i64(s % (m & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x5 = _i64(s % (m & 18446744073709551615))
    mrg_get(state)
    mrg_get(state)
    mrg_get(state)
    mrg_get(state)
    mrg_get(state)
    mrg_get(state)
    return
mrg_type = gsl_rng_type('mrg', 2147483646, 0, 40, mrg_set, mrg_get, mrg_get_double)
gsl_rng_mrg = mrg_type
