"""Translated from rng/ranmar.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i32, _i64, _imod, _ps
from .._types import gsl_rng_type

class ranmar_state_t(_Struct):
    __slots__ = ('i', 'j', 'carry', 'u')

    def __init__(self, i=0, j=0, carry=0, u=None):
        self.i = i
        self.j = j
        self.carry = carry
        self.u = [0] * 97 if u is None else u

    def copy(self):
        return ranmar_state_t(self.i, self.j, self.carry, list(self.u))
two24 = 16777216

def ranmar_get(vstate):
    state = _ps(vstate, ranmar_state_t)
    i = state.i
    j = state.j
    carry = state.carry
    delta = _i64(state.u[i] - state.u[j])
    if delta < 0:
        delta += two24
    state.u[i] = delta & 18446744073709551615
    if i == 0:
        i = 96
    else:
        i = i - 1 & 4294967295
    state.i = i
    if j == 0:
        j = 96
    else:
        j = j - 1 & 4294967295
    state.j = j
    carry += -7654321
    if carry < 0:
        carry += two24 - 3
    state.carry = carry
    delta += -carry
    if delta < 0:
        delta += two24
    return delta & 18446744073709551615

def ranmar_get_double(vstate):
    return ranmar_get(vstate) / 16777216.0

def ranmar_set(vstate, s):
    state = _ps(vstate, ranmar_state_t)
    ij = s // 30082
    kl = s % 30082
    i = _i32(ij // 177 % 177 + 2)
    j = _i32(ij % 177 + 2)
    k = _i32(kl // 169 % 178 + 1)
    l = _i32(kl % 169)
    for a in range(97):
        sum = 0
        t = two24
        for b in range(24):
            m = _imod(_imod(i * j, 179) * k, 179) & 18446744073709551615
            i = j
            j = k
            k = _i32(m)
            l = _imod(53 * l + 1, 169)
            t = t >> 1
            if (l * m & 18446744073709551615) % 64 >= 32:
                sum = sum + t & 18446744073709551615
        state.u[a] = sum
    state.i = 96
    state.j = 32
    state.carry = 362436
ranmar_type = gsl_rng_type('ranmar', 16777215, 0, 792, ranmar_set, ranmar_get, ranmar_get_double)
gsl_rng_ranmar = ranmar_type
