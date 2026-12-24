"""Translated from rng/uni32.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _imod, _ps
from .._types import gsl_rng_type

class uni32_state_t(_Struct):
    __slots__ = ('i', 'j', 'm')

    def __init__(self, i=0, j=0, m=None):
        self.i = i
        self.j = j
        self.m = [0] * 17 if m is None else m

    def copy(self):
        return uni32_state_t(self.i, self.j, list(self.m))
MDIG = 32
m1 = 2147483647
m2 = 65536

def uni32_get(vstate):
    state = _ps(vstate, uni32_state_t)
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

def uni32_get_double(vstate):
    return uni32_get(vstate) / 2147483647.0

def uni32_set(vstate, s):
    state = _ps(vstate, uni32_state_t)
    seed = _i64(s if s < m1 else m1)
    seed -= 1 if _imod(seed, 2) == 0 else 0
    k0 = _i64(9069 % m2)
    k1 = _i64(9069 // m2)
    j0 = _i64((seed & 18446744073709551615) % m2)
    j1 = _i64((seed & 18446744073709551615) // m2)
    for i in range(17):
        seed = j0 * k0
        j1 = _i64(((seed & 18446744073709551615) // m2 + j0 * k1 + j1 * k0 & 18446744073709551615) % (m2 // 2))
        j0 = _i64((seed & 18446744073709551615) % m2)
        state.m[i] = j0 + m2 * j1 & 18446744073709551615
    state.i = 4
    state.j = 16
    return
uni32_type = gsl_rng_type('uni32', 2147483646, 0, 144, uni32_set, uni32_get, uni32_get_double)
gsl_rng_uni32 = uni32_type
