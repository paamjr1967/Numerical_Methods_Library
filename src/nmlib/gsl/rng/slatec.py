"""Translated from rng/slatec.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _imod, _ps
from .._types import gsl_rng_type

class slatec_state_t(_Struct):
    __slots__ = ('x0', 'x1')

    def __init__(self, x0=0, x1=0):
        self.x0 = x0
        self.x1 = x1

    def copy(self):
        return slatec_state_t(self.x0, self.x1)
P = 4194304
a1 = 1536
a0 = 1029
a1ma0 = 507
c = 1731

def slatec_get(vstate):
    state = _ps(vstate, slatec_state_t)
    y0 = a0 * state.x0
    y1 = a1 * state.x1 + a1ma0 * (state.x0 - state.x1) + y0
    y0 = y0 + c
    state.x0 = _imod(y0, 2048)
    y1 = y1 + _idiv(y0 - state.x0, 2048)
    state.x1 = _imod(y1, 2048)
    return state.x1 * 2048 + state.x0 & 18446744073709551615

def slatec_get_double(vstate):
    return slatec_get(vstate) / 4194304.0

def slatec_set(vstate, s):
    state = _ps(vstate, slatec_state_t)
    s = s % 8
    s = s * _idiv(P, 8) & 18446744073709551615
    state.x0 = _i64(s % 2048)
    state.x1 = _i64((s - state.x0 & 18446744073709551615) // 2048)
slatec_type = gsl_rng_type('slatec', 4194303, 0, 16, slatec_set, slatec_get, slatec_get_double)
gsl_rng_slatec = slatec_type
