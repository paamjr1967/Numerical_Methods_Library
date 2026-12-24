"""Translated from rng/vax.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class vax_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return vax_state_t(self.x)

def vax_get(vstate):
    state = _ps(vstate, vax_state_t)
    state.x = 69069 * state.x + 1 & 18446744073709551615 & 4294967295
    return state.x

def vax_get_double(vstate):
    return vax_get(vstate) / 4294967296.0

def vax_set(vstate, s):
    state = _ps(vstate, vax_state_t)
    state.x = s
    return
vax_type = gsl_rng_type('vax', 4294967295, 0, 8, vax_set, vax_get, vax_get_double)
gsl_rng_vax = vax_type
