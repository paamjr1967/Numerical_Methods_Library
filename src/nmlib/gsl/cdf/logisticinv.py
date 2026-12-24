"""Translated from cdf/logisticinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _log

def gsl_cdf_logistic_Pinv(P, a):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return -_inf
    x = a * _log(_fdiv(P, 1.0 - P))
    return x

def gsl_cdf_logistic_Qinv(Q, a):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return -_inf
    x = a * _log((1.0 - Q) / Q if Q else _fdiv(1.0 - Q, Q))
    return x
