"""Translated from rng/fishman20.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return ran_state_t(self.x)
m = 2147483647
a = 48271
q = 44488
r = 3399

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    x = state.x
    h = _i64(x // (q & 18446744073709551615))
    t = _i64(a * (x - h * q) - h * r)
    if t < 0:
        state.x = t + m & 18446744073709551615
    else:
        state.x = t & 18446744073709551615
    return state.x

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 2147483647.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s % (m & 18446744073709551615) == 0:
        s = 1
    state.x = s & (m & 18446744073709551615)
    return
ran_type = gsl_rng_type('fishman20', 2147483646, 1, 8, ran_set, ran_get, ran_get_double)
gsl_rng_fishman20 = ran_type
