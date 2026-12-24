"""Translated from cdf/cauchy.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _atan, _fdiv

def gsl_cdf_cauchy_P(x, a):
    u = x / a if a else _fdiv(x, a)
    if u > -1.0:
        P = 0.5 + _atan(u) / 3.141592653589793
    else:
        P = _atan(-1.0 / u if u else _fdiv(-1.0, u)) / 3.141592653589793
    return P

def gsl_cdf_cauchy_Q(x, a):
    u = x / a if a else _fdiv(x, a)
    if u < 1.0:
        Q = 0.5 - _atan(u) / 3.141592653589793
    else:
        Q = _atan(1.0 / u if u else _fdiv(1.0, u)) / 3.141592653589793
    return Q
