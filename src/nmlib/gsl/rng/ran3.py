"""Translated from rng/ran3.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2010 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _imod, _ps
from .._types import gsl_rng_type

class ran3_state_t(_Struct):
    __slots__ = ('x', 'y', 'buffer')

    def __init__(self, x=0, y=0, buffer=None):
        self.x = x
        self.y = y
        self.buffer = [0] * 56 if buffer is None else buffer

    def copy(self):
        return ran3_state_t(self.x, self.y, list(self.buffer))

def ran3_get(vstate):
    state = _ps(vstate, ran3_state_t)
    state.x = state.x + 1 & 4294967295
    if state.x == 56:
        state.x = 1
    state.y = state.y + 1 & 4294967295
    if state.y == 56:
        state.y = 1
    j = _i64(state.buffer[state.x] - state.buffer[state.y])
    if j < 0:
        j += 1000000000
    state.buffer[state.x] = j & 18446744073709551615
    return j & 18446744073709551615

def ran3_get_double(vstate):
    return ran3_get(vstate) / 1000000000.0

def ran3_set(vstate, s):
    state = _ps(vstate, ran3_state_t)
    if s == 0:
        s = 1
    j = _i64((161803398 - s & 18446744073709551615) % 1000000000)
    if j < 0:
        j += 1000000000
    state.buffer[0] = 0
    state.buffer[55] = j & 18446744073709551615
    k = 1
    for i in range(1, 55):
        n = _imod(21 * i, 55)
        state.buffer[n] = k & 18446744073709551615
        k = j - k
        if k < 0:
            k += 1000000000
        j = _i64(state.buffer[n])
    for i1 in range(4):
        for i in range(1, 56):
            t = _i64(state.buffer[i] - state.buffer[1 + _imod(i + 30, 55)])
            if t < 0:
                t += 1000000000
            state.buffer[i] = t & 18446744073709551615
    state.x = 0
    state.y = 31
    return
ran3_type = gsl_rng_type('ran3', 1000000000, 0, 456, ran3_set, ran3_get, ran3_get_double)
gsl_rng_ran3 = ran3_type
