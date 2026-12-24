"""Translated from rng/gfsr4.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps, _setb
from .._types import gsl_rng_type

class gfsr4_state_t(_Struct):
    __slots__ = ('nd', 'ra')

    def __init__(self, nd=0, ra=None):
        self.nd = nd
        self.ra = [0] * 16384 if ra is None else ra

    def copy(self):
        return gfsr4_state_t(self.nd, list(self.ra))

def gfsr4_get(vstate):
    state = _ps(vstate, gfsr4_state_t)
    state.nd = state.nd + 1 & 16383
    return _setb(state.ra, state.nd, state.ra[state.nd + 15913 & 16383] ^ state.ra[state.nd + 14798 & 16383] ^ state.ra[state.nd + 9396 & 16383] ^ state.ra[state.nd + 6695 & 16383])

def gfsr4_get_double(vstate):
    return gfsr4_get(vstate) / 4294967296.0

def gfsr4_set(vstate, s):
    state = _ps(vstate, gfsr4_state_t)
    msb = 2147483648
    mask = 4294967295
    if s == 0:
        s = 4357
    for i in range(16383 + 1):
        t = 0
        bit = msb
        for j in range(32):
            s = 69069 * s & 18446744073709551615 & 4294967295
            if s & msb:
                t = t | bit
            bit = bit >> 1
        state.ra[i] = t
    else:
        i = max(0, 16383 + 1)
    for i in range(32):
        k = 7 + i * 3
        state.ra[k] = state.ra[k] & mask
        state.ra[k] = state.ra[k] | msb
        mask = mask >> 1
        msb = msb >> 1
    else:
        i = max(0, 32)
    state.nd = i
gfsr4_type = gsl_rng_type('gfsr4', 4294967295, 0, 131080, gfsr4_set, gfsr4_get, gfsr4_get_double)
gsl_rng_gfsr4 = gfsr4_type
