"""Translated from rng/fishman18.c of the GNU Scientific Library 2.9.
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
    state.x = schrage_mult(62089911, state.x, 2147483647, 46341)
    return state.x

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 2147483647.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    if s % 2147483647 == 0:
        s = 1
    state.x = s % 2147483647
    return
ran_type = gsl_rng_type('fishman18', 2147483646, 1, 8, ran_set, ran_get, ran_get_double)
gsl_rng_fishman18 = ran_type
