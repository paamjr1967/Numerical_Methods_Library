"""Translated from rng/rand.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class rand_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return rand_state_t(self.x)

def rand_get(vstate):
    state = _ps(vstate, rand_state_t)
    state.x = 1103515245 * state.x + 12345 & 18446744073709551615 & 2147483647
    return state.x

def rand_get_double(vstate):
    return rand_get(vstate) / 2147483648.0

def rand_set(vstate, s):
    state = _ps(vstate, rand_state_t)
    state.x = s
    return
rand_type = gsl_rng_type('rand', 2147483647, 0, 8, rand_set, rand_get, rand_get_double)
gsl_rng_rand = rand_type
