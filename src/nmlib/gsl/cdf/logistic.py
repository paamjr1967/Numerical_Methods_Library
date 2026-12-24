"""Translated from cdf/logistic.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv

def gsl_cdf_logistic_P(x, a):
    u = x / a if a else _fdiv(x, a)
    if u >= 0.0:
        P = _fdiv(1.0, 1.0 + _exp(-u))
    else:
        P = _fdiv(_exp(u), 1.0 + _exp(u))
    return P

def gsl_cdf_logistic_Q(x, a):
    u = x / a if a else _fdiv(x, a)
    if u >= 0.0:
        Q = _fdiv(_exp(-u), 1.0 + _exp(-u))
    else:
        Q = _fdiv(1.0, 1.0 + _exp(u))
    return Q
