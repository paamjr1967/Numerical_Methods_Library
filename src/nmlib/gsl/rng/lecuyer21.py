"""Translated from rng/lecuyer21.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _imod, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return ran_state_t(self.x)

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    y = _i64(state.x)
    r = 3791 * _idiv(y, 52774)
    y = 40692 * _imod(y, 52774) - r
    if y < 0:
        y += 2147483399
    state.x = y & 18446744073709551615
    return state.x

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 2147483399.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s % 2147483399 == 0:
        s = 1
    state.x = s % 2147483399
    return
ran_type = gsl_rng_type('lecuyer21', 2147483398, 1, 8, ran_set, ran_get, ran_get_double)
gsl_rng_lecuyer21 = ran_type
