"""Translated from rng/transputer.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class transputer_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return transputer_state_t(self.x)

def transputer_get(vstate):
    state = _ps(vstate, transputer_state_t)
    state.x = 1664525 * state.x & 18446744073709551615 & 4294967295
    return state.x

def transputer_get_double(vstate):
    return transputer_get(vstate) / 4294967296.0

def transputer_set(vstate, s):
    state = _ps(vstate, transputer_state_t)
    if s == 0:
        s = 1
    state.x = s
    return
transputer_type = gsl_rng_type('transputer', 4294967295, 1, 8, transputer_set, transputer_get, transputer_get_double)
gsl_rng_transputer = transputer_type
