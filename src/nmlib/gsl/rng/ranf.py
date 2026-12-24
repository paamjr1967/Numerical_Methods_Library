"""Translated from rng/ranf.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class ranf_state_t(_Struct):
    __slots__ = ('x0', 'x1', 'x2')

    def __init__(self, x0=0, x1=0, x2=0):
        self.x0 = x0
        self.x1 = x1
        self.x2 = x2

    def copy(self):
        return ranf_state_t(self.x0, self.x1, self.x2)
a0 = 45429
a1 = 41703
a2 = 10357

def ranf_advance(vstate):
    state = _ps(vstate, ranf_state_t)
    x0 = state.x0
    x1 = state.x1
    x2 = state.x2
    r = a0 * x0 & 18446744073709551615
    state.x0 = r & 65535 & 65535
    r = r >> 16
    r = r + (a0 * x1 + a1 * x0) & 18446744073709551615
    state.x1 = r & 65535 & 65535
    r = r >> 16
    r = r + (a0 * x2 + a1 * x1 + a2 * x0) & 18446744073709551615
    state.x2 = r & 65535 & 65535

def ranf_get(vstate):
    state = _ps(vstate, ranf_state_t)
    ranf_advance(state)
    x1 = state.x1
    x2 = state.x2
    return (x2 << 16) + x1 & 18446744073709551615

def ranf_get_double(vstate):
    state = _ps(vstate, ranf_state_t)
    ranf_advance(state)
    return gsl_ldexp(float(state.x2), -16) + gsl_ldexp(float(state.x1), -32) + gsl_ldexp(float(state.x0), -48)

def ranf_set(vstate, s):
    state = _ps(vstate, ranf_state_t)
    b0 = 55005
    b1 = 47252
    b2 = 23790
    if s == 0:
        x0 = 40145
        x1 = 21500
        x2 = 38018
    else:
        x0 = (s | 1) & 65535 & 65535
        x1 = s >> 16 & 65535 & 65535
        x2 = 0
    r = b0 * x0 & 18446744073709551615
    state.x0 = r & 65535 & 65535
    r = r >> 16
    r = r + (b0 * x1 + b1 * x0) & 18446744073709551615
    state.x1 = r & 65535 & 65535
    r = r >> 16
    r = r + (b0 * x2 + b1 * x1 + b2 * x0) & 18446744073709551615
    state.x2 = r & 65535 & 65535
    return
ranf_type = gsl_rng_type('ranf', 4294967295, 0, 6, ranf_set, ranf_get, ranf_get_double)
gsl_rng_ranf = ranf_type
from ..sys.ldfrexp import gsl_ldexp
