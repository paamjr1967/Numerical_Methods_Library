"""Translated from rng/knuthran.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough, Carlo Perassi
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _i64, _ps
from .._types import gsl_rng_type

class ran_state_t(_Struct):
    __slots__ = ('i', 'aa', 'ran_x')

    def __init__(self, i=0, aa=None, ran_x=None):
        self.i = i
        self.aa = [0] * 2009 if aa is None else aa
        self.ran_x = [0] * 100 if ran_x is None else ran_x

    def copy(self):
        return ran_state_t(self.i, list(self.aa), list(self.ran_x))

def ran_array(aa, n, ran_x):
    aa_b, aa_o = aa or _N
    ran_x_b, ran_x_o = ran_x or _N
    for j in range(100):
        aa_b[aa_o + j] = ran_x_b[ran_x_o + j]
    else:
        j = max(0, 100)
    while j < n:
        aa_b[aa_o + j] = aa_b[aa_o + (j - 100)] - aa_b[aa_o + (j - 37)] & 18446744073709551615 & 1073741823
        j = j + 1 & 4294967295
    i = 0
    while i < 37:
        ran_x_b[ran_x_o + i] = aa_b[aa_o + (j - 100)] - aa_b[aa_o + (j - 37)] & 18446744073709551615 & 1073741823
        i = i + 1 & 4294967295
        j = j + 1 & 4294967295
    while i < 100:
        ran_x_b[ran_x_o + i] = aa_b[aa_o + (j - 100)] - ran_x_b[ran_x_o + (i - 37)] & 18446744073709551615 & 1073741823
        i = i + 1 & 4294967295
        j = j + 1 & 4294967295

def ran_get(vstate):
    state = _ps(vstate, ran_state_t)
    i = state.i
    if i == 0:
        ran_array((state.aa, 0), 2009, (state.ran_x, 0))
    state.i = (i + 1 & 4294967295) % 2009
    return state.aa[i]

def ran_get_double(vstate):
    state = _ps(vstate, ran_state_t)
    return ran_get(state) / 1073741824.0

def ran_set(vstate, s):
    state = _ps(vstate, ran_state_t)
    x = [0] * 199
    ss = _i64(s + 2 & 18446744073709551615 & 1073741822)
    for j in range(100):
        x[j] = ss
        ss = ss << 1
        if ss >= 1073741824:
            ss -= 1073741822
    else:
        j = max(0, 100)
    while j < 199:
        x[j] = 0
        j += 1
    x[1] += 1
    ss = _i64(s & 1073741823)
    t = 69
    while t:
        for j in range(99, 0, -1):
            x[j + j] = x[j]
        else:
            j = min(99, 0)
        j = 198
        while j > 63:
            x[199 - j] = x[j] & 1073741822
            j -= 2
        for j in range(198, 100 - 1, -1):
            if x[j] & 1:
                x[j - 63] = x[j - 63] - x[j] & 1073741823
                x[j - 100] = x[j - 100] - x[j] & 1073741823
        else:
            j = min(198, 100 - 1)
        if ss & 1:
            for j in range(100, 0, -1):
                x[j] = x[j - 1]
            else:
                j = min(100, 0)
            x[0] = x[100]
            if x[100] & 1:
                x[37] = x[37] - x[100] & 1073741823
        if ss:
            ss = ss >> 1
        else:
            t -= 1
    state.i = 0
    for j in range(37):
        state.ran_x[j + 100 - 37] = x[j] & 18446744073709551615
    else:
        j = max(0, 37)
    while j < 100:
        state.ran_x[j - 37] = x[j] & 18446744073709551615
        j += 1
    return
ran_type = gsl_rng_type('knuthran', 1073741823, 0, 16880, ran_set, ran_get, ran_get_double)
gsl_rng_knuthran = ran_type
