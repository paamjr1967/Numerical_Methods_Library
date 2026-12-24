"""Translated from rng/tt.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _ps
from .._types import gsl_rng_type

class tt_state_t(_Struct):
    __slots__ = ('n', 'x')

    def __init__(self, n=0, x=None):
        self.n = n
        self.x = [0] * 25 if x is None else x

    def copy(self):
        return tt_state_t(self.n, list(self.x))
_tt_get_mag01 = [0, 2394935336]

def tt_get(vstate):
    state = _ps(vstate, tt_state_t)
    x = (state.x, 0)
    x_b, x_o = x or _N
    n = state.n
    if n >= 25:
        for i in range(18):
            x_b[x_o + i] = x_b[x_o + (i + 7)] ^ x_b[x_o + i] >> 1 ^ _tt_get_mag01[x_b[x_o + i] % 2]
        else:
            i = max(0, 18)
        while i < 25:
            x_b[x_o + i] = x_b[x_o + (i + -18)] ^ x_b[x_o + i] >> 1 ^ _tt_get_mag01[x_b[x_o + i] % 2]
            i += 1
        n = 0
    y = x_b[x_o + n]
    y = y ^ y << 7 & 18446744073709551615 & 727393536
    y = y ^ y << 15 & 18446744073709551615 & 3683319808
    y = y & 4294967295
    y = y ^ y >> 16
    state.n = n + 1
    return y

def tt_get_double(vstate):
    return tt_get(vstate) / 4294967296.0

def tt_set(vstate, s):
    state = _ps(vstate, tt_state_t)
    init_state = tt_state_t(0, [2515684779, 191386133, 3882666727, 2940125753, 1902095651, 614830253, 1776596463, 3208995137, 2528910203, 2814244901, 3252581815, 2287512009, 766015123, 3059218909, 4292643487, 2166479473, 2340568779, 2287797749, 1310772551, 1520096729, 1361841155, 3934616781, 1287770895, 2291247265, 2797054683])
    if s == 0:
        state._set(init_state)
    else:
        state.n = 0
        state.x[0] = s & 4294967295
        for i in range(1, 25):
            state.x[i] = 69069 * state.x[i - 1] & 18446744073709551615 & 4294967295
    return
tt_type = gsl_rng_type('tt800', 4294967295, 0, 208, tt_set, tt_get, tt_get_double)
gsl_rng_tt800 = tt_type
