"""Translated from rng/coveyou.c of the GNU Scientific Library 2.9.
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
    state.x = state.x * (state.x + 1) & 18446744073709551615 & 4294967295
    return state.x

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 4294967296.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    diff = (s % 4 - 2 & 18446744073709551615) % 4294967295
    if diff:
        state.x = s - diff & 18446744073709551615 & 4294967295
    else:
        state.x = s & 4294967295
    return
ran_type = gsl_rng_type('coveyou', 4294967294, 2, 8, ran_set, ran_get, ran_get_double)
gsl_rng_coveyou = ran_type
