"""Translated from rng/ran2.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran2_state_t(_Struct):
    __slots__ = ('x', 'y', 'n', 'shuffle')

    def __init__(self, x=0, y=0, n=0, shuffle=None):
        self.x = x
        self.y = y
        self.n = n
        self.shuffle = [0] * 32 if shuffle is None else shuffle

    def copy(self):
        return ran2_state_t(self.x, self.y, self.n, list(self.shuffle))
m1 = 2147483563
a1 = 40014
q1 = 53668
r1 = 12211
m2 = 2147483399
a2 = 40692
q2 = 52774
r2 = 3791

def ran2_get(vstate):
    state = _ps(vstate, ran2_state_t)
    x = state.x
    y = state.y
    h1 = _i64(x // (q1 & 18446744073709551615))
    t1 = _i64(a1 * (x - h1 * q1) - h1 * r1)
    h2 = _i64(y // (q2 & 18446744073709551615))
    t2 = _i64(a2 * (y - h2 * q2) - h2 * r2)
    if t1 < 0:
        t1 += m1
    if t2 < 0:
        t2 += m2
    state.x = t1 & 18446744073709551615
    state.y = t2 & 18446744073709551615
    j = state.n // 67108862
    delta = _i64(state.shuffle[j] - t2)
    if delta < 1:
        delta += m1 - 1
    state.n = delta & 18446744073709551615
    state.shuffle[j] = t1 & 18446744073709551615
    return state.n

def ran2_get_double(vstate):
    x_max = 0.99999988
    x = ran2_get(vstate) / 2147483563.0
    if x > x_max:
        return x_max
    return x

def ran2_set(vstate, s):
    state = _ps(vstate, ran2_state_t)
    if s == 0:
        s = 1
    state.y = s
    for i in range(8):
        h = _i64(s // (q1 & 18446744073709551615))
        t = _i64(a1 * (s - h * q1) - h * r1)
        if t < 0:
            t += m1
        s = t & 18446744073709551615
    for i in range(31, 0 - 1, -1):
        h = _i64(s // (q1 & 18446744073709551615))
        t = _i64(a1 * (s - h * q1) - h * r1)
        if t < 0:
            t += m1
        s = t & 18446744073709551615
        state.shuffle[i] = s
    state.x = s
    state.n = s
    return
ran2_type = gsl_rng_type('ran2', 2147483562, 1, 280, ran2_set, ran2_get, ran2_get_double)
gsl_rng_ran2 = ran2_type
