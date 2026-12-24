"""Translated from cdf/weibullinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _log, _pow

def gsl_cdf_weibull_Pinv(P, a, b):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return 0.0
    x = a * _pow(-gsl_sf_log1p(-P), 1.0 / b if b else _fdiv(1.0, b))
    return x

def gsl_cdf_weibull_Qinv(Q, a, b):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return 0.0
    x = a * _pow(-_log(Q), 1.0 / b if b else _fdiv(1.0, b))
    return x
from ..specfunc.log_.log1p import gsl_sf_log1p
