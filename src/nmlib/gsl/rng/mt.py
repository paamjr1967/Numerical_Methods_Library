"""Translated from rng/mt.c of the GNU Scientific Library 2.9.
Original implementation was copyright (C) 1997 Makoto Matsumoto and
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _ps
from .._types import gsl_rng_type

class mt_state_t(_Struct):
    __slots__ = ('mt', 'mti')

    def __init__(self, mt=None, mti=0):
        self.mt = [0] * 624 if mt is None else mt
        self.mti = mti

    def copy(self):
        return mt_state_t(list(self.mt), self.mti)
UPPER_MASK = 2147483648
LOWER_MASK = 2147483647
gsl_rng_default_seed = 0

def mt_get(vstate):
    state = _ps(vstate, mt_state_t)
    mt = (state.mt, 0)
    mt_b, mt_o = mt or _N
    if state.mti >= 624:
        for kk in range(227):
            y = mt_b[mt_o + kk] & UPPER_MASK | mt_b[mt_o + (kk + 1)] & LOWER_MASK
            mt_b[mt_o + kk] = mt_b[mt_o + (kk + 397)] ^ y >> 1 ^ (2567483615 if y & 1 else 0)
        else:
            kk = max(0, 227)
        while kk < 623:
            y = mt_b[mt_o + kk] & UPPER_MASK | mt_b[mt_o + (kk + 1)] & LOWER_MASK
            mt_b[mt_o + kk] = mt_b[mt_o + (kk + -227)] ^ y >> 1 ^ (2567483615 if y & 1 else 0)
            kk += 1
        y = mt_b[mt_o + 623] & UPPER_MASK | mt_b[mt_o] & LOWER_MASK
        mt_b[mt_o + 623] = mt_b[mt_o + 396] ^ y >> 1 ^ (2567483615 if y & 1 else 0)
        state.mti = 0
    k = mt_b[mt_o + state.mti]
    k = k ^ k >> 11
    k = k ^ k << 7 & 18446744073709551615 & 2636928640
    k = k ^ k << 15 & 18446744073709551615 & 4022730752
    k = k ^ k >> 18
    state.mti += 1
    return k

def mt_get_double(vstate):
    return mt_get(vstate) / 4294967296.0

def mt_set(vstate, s):
    state = _ps(vstate, mt_state_t)
    if s == 0:
        s = 4357
    state.mt[0] = s & 4294967295
    for i in range(1, 624):
        state.mt[i] = 1812433253 * (state.mt[i - 1] ^ state.mt[i - 1] >> 30) + i & 18446744073709551615
        state.mt[i] = state.mt[i] & 4294967295
    else:
        i = max(1, 624)
    state.mti = i

def mt_1999_set(vstate, s):
    state = _ps(vstate, mt_state_t)
    if s == 0:
        s = 4357
    for i in range(624):
        state.mt[i] = s & 4294901760
        s = 69069 * s + 1 & 18446744073709551615 & 4294967295
        state.mt[i] = state.mt[i] | (s & 4294901760) >> 16
        s = 69069 * s + 1 & 18446744073709551615 & 4294967295
    else:
        i = max(0, 624)
    state.mti = i

def mt_1998_set(vstate, s):
    state = _ps(vstate, mt_state_t)
    if s == 0:
        s = 4357
    state.mt[0] = s & 4294967295
    for i in range(1, 624):
        state.mt[i] = 69069 * state.mt[i - 1] & 18446744073709551615 & 4294967295
    else:
        i = max(1, 624)
    state.mti = i
mt_type = gsl_rng_type('mt19937', 4294967295, 0, 5000, mt_set, mt_get, mt_get_double)
mt_1999_type = gsl_rng_type('mt19937_1999', 4294967295, 0, 5000, mt_1999_set, mt_get, mt_get_double)
mt_1998_type = gsl_rng_type('mt19937_1998', 4294967295, 0, 5000, mt_1998_set, mt_get, mt_get_double)
gsl_rng_mt19937 = mt_type
gsl_rng_mt19937_1999 = mt_1999_type
gsl_rng_mt19937_1998 = mt_1998_type
gsl_rng_default = mt_type
