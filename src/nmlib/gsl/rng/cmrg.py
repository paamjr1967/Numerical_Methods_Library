"""Translated from rng/cmrg.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _ps
from .._types import gsl_rng_type

class cmrg_state_t(_Struct):
    __slots__ = ('x1', 'x2', 'x3', 'y1', 'y2', 'y3')

    def __init__(self, x1=0, x2=0, x3=0, y1=0, y2=0, y3=0):
        self.x1 = x1
        self.x2 = x2
        self.x3 = x3
        self.y1 = y1
        self.y2 = y2
        self.y3 = y3

    def copy(self):
        return cmrg_state_t(self.x1, self.x2, self.x3, self.y1, self.y2, self.y3)
m1 = 2147483647
m2 = 2145483479
a2 = 63308
qa2 = 33921
ra2 = 12979
a3 = -183326
qa3 = 11714
ra3 = 2883
b1 = 86098
qb1 = 24919
rb1 = 7417
b3 = -539608
qb3 = 3976
rb3 = 2071

def cmrg_get(vstate):
    state = _ps(vstate, cmrg_state_t)
    h3 = _idiv(state.x3, qa3)
    p3 = -a3 * (state.x3 - h3 * qa3) - h3 * ra3
    h2 = _idiv(state.x2, qa2)
    p2 = a2 * (state.x2 - h2 * qa2) - h2 * ra2
    if p3 < 0:
        p3 += m1
    if p2 < 0:
        p2 += m1
    state.x3 = state.x2
    state.x2 = state.x1
    state.x1 = p2 - p3
    if state.x1 < 0:
        state.x1 += m1
    h3 = _idiv(state.y3, qb3)
    p3 = -b3 * (state.y3 - h3 * qb3) - h3 * rb3
    h1 = _idiv(state.y1, qb1)
    p1 = b1 * (state.y1 - h1 * qb1) - h1 * rb1
    if p3 < 0:
        p3 += m2
    if p1 < 0:
        p1 += m2
    state.y3 = state.y2
    state.y2 = state.y1
    state.y1 = p1 - p3
    if state.y1 < 0:
        state.y1 += m2
    if state.x1 < state.y1:
        return state.x1 - state.y1 + m1 & 18446744073709551615
    else:
        return state.x1 - state.y1 & 18446744073709551615

def cmrg_get_double(vstate):
    return cmrg_get(vstate) / 2147483647.0

def cmrg_set(vstate, s):
    state = _ps(vstate, cmrg_state_t)
    if s == 0:
        s = 1
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x1 = _i64(s % (m1 & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x2 = _i64(s % (m1 & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.x3 = _i64(s % (m1 & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.y1 = _i64(s % (m2 & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.y2 = _i64(s % (m2 & 18446744073709551615))
    s = 69069 * s & 18446744073709551615 & 4294967295
    state.y3 = _i64(s % (m2 & 18446744073709551615))
    cmrg_get(state)
    cmrg_get(state)
    cmrg_get(state)
    cmrg_get(state)
    cmrg_get(state)
    cmrg_get(state)
    cmrg_get(state)
cmrg_type = gsl_rng_type('cmrg', 2147483646, 0, 48, cmrg_set, cmrg_get, cmrg_get_double)
gsl_rng_cmrg = cmrg_type
