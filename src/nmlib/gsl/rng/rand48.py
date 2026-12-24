"""Translated from rng/rand48.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class rand48_state_t(_Struct):
    __slots__ = ('x0', 'x1', 'x2')

    def __init__(self, x0=0, x1=0, x2=0):
        self.x0 = x0
        self.x1 = x1
        self.x2 = x2

    def copy(self):
        return rand48_state_t(self.x0, self.x1, self.x2)
a0 = 58989
a1 = 57068
a2 = 5
c0 = 11

def rand48_advance(vstate):
    state = _ps(vstate, rand48_state_t)
    x0 = state.x0
    x1 = state.x1
    x2 = state.x2
    a = a0 * x0 + c0 & 18446744073709551615
    state.x0 = a & 65535 & 65535
    a = a >> 16
    a = a + (a0 * x1 + a1 * x0) & 18446744073709551615
    state.x1 = a & 65535 & 65535
    a = a >> 16
    a = a + (a0 * x2 + a1 * x1 + a2 * x0) & 18446744073709551615
    state.x2 = a & 65535 & 65535

def rand48_get(vstate):
    state = _ps(vstate, rand48_state_t)
    rand48_advance(state)
    x2 = state.x2
    x1 = state.x1
    return (x2 << 16) + x1 & 18446744073709551615

def rand48_get_double(vstate):
    state = _ps(vstate, rand48_state_t)
    rand48_advance(state)
    return gsl_ldexp(float(state.x2), -16) + gsl_ldexp(float(state.x1), -32) + gsl_ldexp(float(state.x0), -48)

def rand48_set(vstate, s):
    state = _ps(vstate, rand48_state_t)
    if s == 0:
        state.x0 = 13070
        state.x1 = 43981
        state.x2 = 4660
    else:
        state.x0 = 13070
        state.x1 = s & 65535 & 65535
        state.x2 = s >> 16 & 65535 & 65535
    return
rand48_type = gsl_rng_type('rand48', 4294967295, 0, 6, rand48_set, rand48_get, rand48_get_double)
gsl_rng_rand48 = rand48_type
from ..sys.ldfrexp import gsl_ldexp
