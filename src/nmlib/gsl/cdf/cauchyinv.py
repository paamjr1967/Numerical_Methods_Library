"""Translated from cdf/cauchyinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _tan

def gsl_cdf_cauchy_Pinv(P, a):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return -_inf
    if P > 0.5:
        x = a * _tan(3.141592653589793 * (P - 0.5))
    else:
        x = _fdiv(-a, _tan(3.141592653589793 * P))
    return x

def gsl_cdf_cauchy_Qinv(Q, a):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return -_inf
    if Q > 0.5:
        x = a * _tan(3.141592653589793 * (0.5 - Q))
    else:
        x = _fdiv(a, _tan(3.141592653589793 * Q))
    return x
