"""Translated from rng/zuf.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _i64, _idiv, _imod, _int, _ps
from .._types import gsl_rng_type

class zuf_state_t(_Struct):
    __slots__ = ('n', 'u')

    def __init__(self, n=0, u=None):
        self.n = n
        self.u = [0] * 607 if u is None else u

    def copy(self):
        return zuf_state_t(self.n, list(self.u))
zuf_randmax = 16777216

def zuf_get(vstate):
    state = _ps(vstate, zuf_state_t)
    n = state.n
    m = _imod(n - 273 + 607, 607)
    t = state.u[n] + state.u[m] & 18446744073709551615
    while t > zuf_randmax:
        t = t - zuf_randmax & 18446744073709551615
    state.u[n] = t
    if n == 606:
        state.n = 0
    else:
        state.n = n + 1
    return t

def zuf_get_double(vstate):
    return zuf_get(vstate) / 16777216.0

def zuf_set(vstate, s):
    kl = 9373
    ij = 1802
    state = _ps(vstate, zuf_state_t)
    state.n = 0
    if s == 0:
        s = 1802
    ij = _i64(s)
    i = _imod(_idiv(ij, 177), 177) + 2
    j = _imod(ij, 177) + 2
    k = _imod(_idiv(kl, 169), 178) + 1
    l = _imod(kl, 169)
    for ii in range(607):
        x = 0.0
        y = 0.5
        for jj in range(1, 24 + 1):
            m = _imod(_imod(i * j, 179) * k, 179)
            i = j
            j = k
            k = m
            l = _imod(l * 53 + 1, 169)
            if _imod(l * m, 64) >= 32:
                x += y
            y *= 0.5
        state.u[ii] = _int(x * zuf_randmax) & 18446744073709551615
zuf_type = gsl_rng_type('zuf', 16777215, 0, 4864, zuf_set, zuf_get, zuf_get_double)
gsl_rng_zuf = zuf_type
