"""Translated from rng/minstd.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class minstd_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return minstd_state_t(self.x)
m = 2147483647
a = 16807
q = 127773
r = 2836

def minstd_get(vstate):
    state = _ps(vstate, minstd_state_t)
    x = state.x
    h = _i64(x // (q & 18446744073709551615))
    t = _i64(a * (x - h * q) - h * r)
    if t < 0:
        state.x = t + m & 18446744073709551615
    else:
        state.x = t & 18446744073709551615
    return state.x

def minstd_get_double(vstate):
    return minstd_get(vstate) / 2147483647.0

def minstd_set(vstate, s):
    state = _ps(vstate, minstd_state_t)
    if s == 0:
        s = 1
    state.x = s
    return
minstd_type = gsl_rng_type('minstd', 2147483646, 1, 8, minstd_set, minstd_get, minstd_get_double)
gsl_rng_minstd = minstd_type
