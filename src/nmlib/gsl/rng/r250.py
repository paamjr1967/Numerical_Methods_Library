"""Translated from rng/r250.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_rng_type

class r250_state_t(_Struct):
    __slots__ = ('i', 'x')

    def __init__(self, i=0, x=None):
        self.i = i
        self.x = [0] * 250 if x is None else x

    def copy(self):
        return r250_state_t(self.i, list(self.x))

def r250_get(vstate):
    state = _ps(vstate, r250_state_t)
    i = state.i
    if i >= 147:
        j = i - 147
    else:
        j = i + 103
    k = state.x[i] ^ state.x[j]
    state.x[i] = k
    if i >= 249:
        state.i = 0
    else:
        state.i = i + 1
    return k

def r250_get_double(vstate):
    return r250_get(vstate) / 4294967296.0

def r250_set(vstate, s):
    state = _ps(vstate, r250_state_t)
    if s == 0:
        s = 1
    state.i = 0
    for i in range(250):
        s = 69069 * s & 18446744073709551615 & 4294967295
        state.x[i] = s
    msb = 2147483648
    mask = 4294967295
    for i in range(32):
        k = 7 * i + 3
        state.x[k] = state.x[k] & mask
        state.x[k] = state.x[k] | msb
        mask = mask >> 1
        msb = msb >> 1
    return
r250_type = gsl_rng_type('r250', 4294967295, 0, 2008, r250_set, r250_get, r250_get_double)
gsl_rng_r250 = r250_type
