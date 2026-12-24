"""Translated from rng/fishman2x.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('x', 'y', 'z')

    def __init__(self, x=0, y=0, z=0):
        self.x = x
        self.y = y
        self.z = z

    def copy(self):
        return ran_state_t(self.x, self.y, self.z)

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    r = _i64(3399 * (state.x // 44488))
    y = _i64(48271 * (state.x % 44488) - r)
    if y < 0:
        y += 2147483647
    state.x = y & 18446744073709551615
    r = _i64(3791 * (state.y // 52774))
    y = _i64(40692 * (state.y % 52774) - r)
    if y < 0:
        y += 2147483399
    state.y = y & 18446744073709551615
    state.z = state.x - state.y & 18446744073709551615 if state.x > state.y else 2147483647 + state.x - state.y & 18446744073709551615
    return state.z

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 2147483647.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s % 2147483647 == 0 or s % 2147483399 == 0:
        s = 1
    state.x = s % 2147483647
    state.y = s % 2147483399
    state.z = state.x - state.y & 18446744073709551615 if state.x > state.y else 2147483647 + state.x - state.y & 18446744073709551615
    return
ran_type = gsl_rng_type('fishman2x', 2147483646, 0, 24, ran_set, ran_get, ran_get_double)
gsl_rng_fishman2x = ran_type
