"""Translated from rng/uni.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _ps
from .._types import gsl_rng_type

class uni_state_t(_Struct):
    __slots__ = ('i', 'j', 'm')

    def __init__(self, i=0, j=0, m=None):
        self.i = i
        self.j = j
        self.m = [0] * 17 if m is None else m

    def copy(self):
        return uni_state_t(self.i, self.j, list(self.m))
MDIG = 16
m1 = 32767
m2 = 256

def uni_get(vstate):
    state = _ps(vstate, uni_state_t)
    i = state.i
    j = state.j
    k = _i64(state.m[i] - state.m[j])
    if k < 0:
        k += m1
    state.m[j] = k & 18446744073709551615
    if i == 0:
        state.i = 16
    else:
        state.i -= 1
    if j == 0:
        state.j = 16
    else:
        state.j -= 1
    return k & 18446744073709551615

def uni_get_double(vstate):
    return uni_get(vstate) / 32767.0

def uni_set(vstate, s):
    state = _ps(vstate, uni_state_t)
    s = 2 * s + 1 & 18446744073709551615
    seed = (s if s < m1 else m1) & 4294967295
    k0 = 9069 % m2
    k1 = 9069 // m2
    j0 = seed % m2
    j1 = seed // m2
    for i in range(17):
        seed = j0 * k0 & 4294967295
        j1 = (seed // m2 + j0 * k1 + j1 * k0 & 4294967295) % (m2 // 2)
        j0 = seed % m2
        state.m[i] = j0 + m2 * j1 & 18446744073709551615
    state.i = 4
    state.j = 16
    return
uni_type = gsl_rng_type('uni', 32766, 0, 144, uni_set, uni_get, uni_get_double)
gsl_rng_uni = uni_type
