"""Translated from rng/ranlux.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _ps
from .._types import gsl_rng_type

class ranlux_state_t(_Struct):
    __slots__ = ('i', 'j', 'n', 'skip', 'carry', 'u')

    def __init__(self, i=0, j=0, n=0, skip=0, carry=0, u=None):
        self.i = i
        self.j = j
        self.n = n
        self.skip = skip
        self.carry = carry
        self.u = [0] * 24 if u is None else u

    def copy(self):
        return ranlux_state_t(self.i, self.j, self.n, self.skip, self.carry, list(self.u))
mask_lo = 16777215
mask_hi = 18446744073692774400
two24 = 16777216

def increment_state(state):
    i = state.i
    j = state.j
    delta = _i64(state.u[j] - state.u[i] - state.carry)
    if delta & 18446744073709551615 & mask_hi:
        state.carry = 1
        delta = _i64(delta & 18446744073709551615 & mask_lo)
    else:
        state.carry = 0
    state.u[i] = delta & 18446744073709551615
    if i == 0:
        i = 23
    else:
        i = i - 1 & 4294967295
    state.i = i
    if j == 0:
        j = 23
    else:
        j = j - 1 & 4294967295
    state.j = j
    return delta & 18446744073709551615

def ranlux_get(vstate):
    state = _ps(vstate, ranlux_state_t)
    skip = state.skip
    r = increment_state(state)
    state.n = state.n + 1 & 4294967295
    if state.n == 24:
        state.n = 0
        for i in range(skip):
            increment_state(state)
    return r

def ranlux_get_double(vstate):
    return ranlux_get(vstate) / 16777216.0

def ranlux_set_lux(vstate, s, luxury):
    state = _ps(vstate, ranlux_state_t)
    if s == 0:
        s = 314159265
    seed = _i64(s)
    for i in range(24):
        k = _idiv(seed, 53668) & 18446744073709551615
        seed = _i64(40014 * (seed - k * 53668) - k * 12211)
        if seed < 0:
            seed += 2147483563
        state.u[i] = (seed & 18446744073709551615) % two24
    state.i = 23
    state.j = 9
    state.n = 0
    state.skip = luxury - 24 & 4294967295
    if state.u[23] & mask_hi:
        state.carry = 1
    else:
        state.carry = 0

def ranlux_set(vstate, s):
    ranlux_set_lux(vstate, s, 223)

def ranlux389_set(vstate, s):
    ranlux_set_lux(vstate, s, 389)
ranlux_type = gsl_rng_type('ranlux', 16777215, 0, 216, ranlux_set, ranlux_get, ranlux_get_double)
ranlux389_type = gsl_rng_type('ranlux389', 16777215, 0, 216, ranlux389_set, ranlux_get, ranlux_get_double)
gsl_rng_ranlux = ranlux_type
gsl_rng_ranlux389 = ranlux389_type
