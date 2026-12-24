"""Translated from cdf/laplace.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv

def gsl_cdf_laplace_P(x, a):
    u = x / a if a else _fdiv(x, a)
    if u > 0.0:
        P = 0.5 + 0.5 * (1.0 - _exp(-u))
    else:
        P = 0.5 * _exp(u)
    return P

def gsl_cdf_laplace_Q(x, a):
    u = x / a if a else _fdiv(x, a)
    if u > 0.0:
        Q = 0.5 * _exp(-u)
    else:
        Q = 1.0 - 0.5 * _exp(u)
    return Q
