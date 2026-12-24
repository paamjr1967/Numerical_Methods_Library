"""Translated from cdf/laplaceinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _inf, _log

def gsl_cdf_laplace_Pinv(P, a):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return -_inf
    if P < 0.5:
        x = a * _log(2.0 * P)
    else:
        x = -a * _log(2.0 * (1.0 - P))
    return x

def gsl_cdf_laplace_Qinv(Q, a):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return -_inf
    if Q < 0.5:
        x = -a * _log(2.0 * Q)
    else:
        x = a * _log(2.0 * (1.0 - Q))
    return x
