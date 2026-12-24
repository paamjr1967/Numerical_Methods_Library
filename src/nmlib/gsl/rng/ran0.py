"""Translated from rng/ran0.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran0_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return ran0_state_t(self.x)
m = 2147483647
a = 16807
q = 127773
r = 2836
mask = 123459876

def ran0_get(vstate):
    state = _ps(vstate, ran0_state_t)
    x = state.x
    h = _i64(x // (q & 18446744073709551615))
    t = _i64(a * (x - h * q) - h * r)
    if t < 0:
        state.x = t + m & 18446744073709551615
    else:
        state.x = t & 18446744073709551615
    return state.x

def ran0_get_double(vstate):
    return ran0_get(vstate) / 2147483647.0

def ran0_set(vstate, s):
    state = _ps(vstate, ran0_state_t)
    if s == mask:
        gsl_error('ran0 should not use seed == mask', 4)
        return
    state.x = s ^ mask
    return
ran0_type = gsl_rng_type('ran0', 2147483646, 1, 8, ran0_set, ran0_get, ran0_get_double)
gsl_rng_ran0 = ran0_type
from .._err import gsl_error
