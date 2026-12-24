"""Translated from rng/waterman14.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return ran_state_t(self.x)

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    state.x = 1566083941 * state.x & 18446744073709551615 & 4294967295
    return state.x

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 4294967296.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s == 0:
        s = 1
    state.x = s & 4294967295
    return
ran_type = gsl_rng_type('waterman14', 4294967295, 1, 8, ran_set, ran_get, ran_get_double)
gsl_rng_waterman14 = ran_type
