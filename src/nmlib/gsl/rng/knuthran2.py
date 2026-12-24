"""Translated from rng/knuthran2.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('x0', 'x1')

    def __init__(self, x0=0, x1=0):
        self.x0 = x0
        self.x1 = x1

    def copy(self):
        return ran_state_t(self.x0, self.x1)

def schrage(a, b, m):
    if a == 0:
        return 0
    q = m // a
    t = 2 * m - m % a * (b // q) & 18446744073709551615
    if t >= m:
        t = t - m & 18446744073709551615
    t = t + a * (b % q) & 18446744073709551615
    return t - m & 18446744073709551615 if t >= m else t

def schrage_mult(a, b, m, sqrtm):
    t0 = schrage(sqrtm, b, m)
    t1 = schrage(a // sqrtm, t0, m)
    t2 = schrage(a % sqrtm, b, m)
    t = t1 + t2 & 18446744073709551615
    return t - m & 18446744073709551615 if t >= m else t

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    xtmp = state.x1
    state.x1 = schrage_mult(271828183, state.x1, 2147483647, 46341) + schrage_mult(1833324378, state.x0, 2147483647, 46341) & 18446744073709551615
    if state.x1 >= 2147483647:
        state.x1 = state.x1 - 2147483647 & 18446744073709551615
    state.x0 = xtmp
    return state.x1

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 2147483647.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s % 2147483647 == 0:
        s = 1
    state.x0 = s % 2147483647
    state.x1 = s % 2147483647
    return
ran_type = gsl_rng_type('knuthran2', 2147483646, 0, 16, ran_set, ran_get, ran_get_double)
gsl_rng_knuthran2 = ran_type
