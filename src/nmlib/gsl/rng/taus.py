"""Translated from rng/taus.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class taus_state_t(_Struct):
    __slots__ = ('s1', 's2', 's3')

    def __init__(self, s1=0, s2=0, s3=0):
        self.s1 = s1
        self.s2 = s2
        self.s3 = s3

    def copy(self):
        return taus_state_t(self.s1, self.s2, self.s3)

def taus_get(vstate):
    state = _ps(vstate, taus_state_t)
    state.s1 = (state.s1 & 4294967294) << 12 & 18446744073709551615 & 4294967295 ^ (state.s1 << 13 & 18446744073709551615 & 4294967295 ^ state.s1) >> 19
    state.s2 = (state.s2 & 4294967288) << 4 & 18446744073709551615 & 4294967295 ^ (state.s2 << 2 & 18446744073709551615 & 4294967295 ^ state.s2) >> 25
    state.s3 = (state.s3 & 4294967280) << 17 & 18446744073709551615 & 4294967295 ^ (state.s3 << 3 & 18446744073709551615 & 4294967295 ^ state.s3) >> 11
    return state.s1 ^ state.s2 ^ state.s3

def taus_get_double(vstate):
    return taus_get(vstate) / 4294967296.0

def taus_set(vstate, s):
    state = _ps(vstate, taus_state_t)
    if s == 0:
        s = 1
    state.s1 = 69069 * s & 18446744073709551615 & 4294967295
    state.s2 = 69069 * state.s1 & 18446744073709551615 & 4294967295
    state.s3 = 69069 * state.s2 & 18446744073709551615 & 4294967295
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    return

def taus2_set(vstate, s):
    state = _ps(vstate, taus_state_t)
    if s == 0:
        s = 1
    state.s1 = 69069 * s & 18446744073709551615 & 4294967295
    if state.s1 < 2:
        state.s1 = state.s1 + 2 & 18446744073709551615
    state.s2 = 69069 * state.s1 & 18446744073709551615 & 4294967295
    if state.s2 < 8:
        state.s2 = state.s2 + 8 & 18446744073709551615
    state.s3 = 69069 * state.s2 & 18446744073709551615 & 4294967295
    if state.s3 < 16:
        state.s3 = state.s3 + 16 & 18446744073709551615
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    taus_get(state)
    return
taus_type = gsl_rng_type('taus', 4294967295, 0, 24, taus_set, taus_get, taus_get_double)
gsl_rng_taus = taus_type
taus2_type = gsl_rng_type('taus2', 4294967295, 0, 24, taus2_set, taus_get, taus_get_double)
gsl_rng_taus2 = taus2_type
