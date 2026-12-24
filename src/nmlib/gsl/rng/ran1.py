"""Translated from rng/ran1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran1_state_t(_Struct):
    __slots__ = ('x', 'n', 'shuffle')

    def __init__(self, x=0, n=0, shuffle=None):
        self.x = x
        self.n = n
        self.shuffle = [0] * 32 if shuffle is None else shuffle

    def copy(self):
        return ran1_state_t(self.x, self.n, list(self.shuffle))
m = 2147483647
a = 16807
q = 127773
r = 2836

def ran1_get(vstate):
    state = _ps(vstate, ran1_state_t)
    x = state.x
    h = _i64(x // (q & 18446744073709551615))
    t = _i64(a * (x - h * q) - h * r)
    if t < 0:
        state.x = t + m & 18446744073709551615
    else:
        state.x = t & 18446744073709551615
    j = state.n // 67108864
    state.n = state.shuffle[j]
    state.shuffle[j] = state.x
    return state.n

def ran1_get_double(vstate):
    x_max = 0.99999988
    x = ran1_get(vstate) / 2147483647.0
    if x > x_max:
        return x_max
    return x

def ran1_set(vstate, s):
    state = _ps(vstate, ran1_state_t)
    if s == 0:
        s = 1
    for i in range(8):
        h = _i64(s // (q & 18446744073709551615))
        t = _i64(a * (s - h * q) - h * r)
        if t < 0:
            t += m
        s = t & 18446744073709551615
    for i in range(31, 0 - 1, -1):
        h = _i64(s // (q & 18446744073709551615))
        t = _i64(a * (s - h * q) - h * r)
        if t < 0:
            t += m
        s = t & 18446744073709551615
        state.shuffle[i] = s
    state.x = s
    state.n = s
    return
ran1_type = gsl_rng_type('ran1', 2147483646, 1, 272, ran1_set, ran1_get, ran1_get_double)
gsl_rng_ran1 = ran1_type
