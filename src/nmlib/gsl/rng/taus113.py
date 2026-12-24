"""Translated from rng/taus113.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Atakan Gurkan
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class taus113_state_t(_Struct):
    __slots__ = ('z1', 'z2', 'z3', 'z4')

    def __init__(self, z1=0, z2=0, z3=0, z4=0):
        self.z1 = z1
        self.z2 = z2
        self.z3 = z3
        self.z4 = z4

    def copy(self):
        return taus113_state_t(self.z1, self.z2, self.z3, self.z4)

def taus113_get(vstate):
    state = _ps(vstate, taus113_state_t)
    b1 = (state.z1 << 6 & 18446744073709551615 & 4294967295 ^ state.z1) >> 13
    state.z1 = (state.z1 & 4294967294) << 18 & 18446744073709551615 & 4294967295 ^ b1
    b2 = (state.z2 << 2 & 18446744073709551615 & 4294967295 ^ state.z2) >> 27
    state.z2 = (state.z2 & 4294967288) << 2 & 18446744073709551615 & 4294967295 ^ b2
    b3 = (state.z3 << 13 & 18446744073709551615 & 4294967295 ^ state.z3) >> 21
    state.z3 = (state.z3 & 4294967280) << 7 & 18446744073709551615 & 4294967295 ^ b3
    b4 = (state.z4 << 3 & 18446744073709551615 & 4294967295 ^ state.z4) >> 12
    state.z4 = (state.z4 & 4294967168) << 13 & 18446744073709551615 & 4294967295 ^ b4
    return state.z1 ^ state.z2 ^ state.z3 ^ state.z4

def taus113_get_double(vstate):
    return taus113_get(vstate) / 4294967296.0

def taus113_set(vstate, s):
    state = _ps(vstate, taus113_state_t)
    if not s:
        s = 1
    state.z1 = 69069 * s & 18446744073709551615 & 4294967295
    if state.z1 < 2:
        state.z1 = state.z1 + 2 & 18446744073709551615
    state.z2 = 69069 * state.z1 & 18446744073709551615 & 4294967295
    if state.z2 < 8:
        state.z2 = state.z2 + 8 & 18446744073709551615
    state.z3 = 69069 * state.z2 & 18446744073709551615 & 4294967295
    if state.z3 < 16:
        state.z3 = state.z3 + 16 & 18446744073709551615
    state.z4 = 69069 * state.z3 & 18446744073709551615 & 4294967295
    if state.z4 < 128:
        state.z4 = state.z4 + 128 & 18446744073709551615
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    taus113_get(state)
    return
taus113_type = gsl_rng_type('taus113', 4294967295, 0, 32, taus113_set, taus113_get, taus113_get_double)
gsl_rng_taus113 = taus113_type
