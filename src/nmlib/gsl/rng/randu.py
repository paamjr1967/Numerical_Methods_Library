"""Translated from rng/randu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class randu_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return randu_state_t(self.x)
a = 65539

def randu_get(vstate):
    state = _ps(vstate, randu_state_t)
    state.x = a * state.x & 18446744073709551615 & 2147483647
    return state.x

def randu_get_double(vstate):
    return randu_get(vstate) / 2147483648.0

def randu_set(vstate, s):
    state = _ps(vstate, randu_state_t)
    if s == 0:
        s = 1
    state.x = s
    return
randu_type = gsl_rng_type('randu', 2147483647, 1, 8, randu_set, randu_get, randu_get_double)
gsl_rng_randu = randu_type
