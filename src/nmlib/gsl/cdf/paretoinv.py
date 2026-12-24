"""Translated from cdf/paretoinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _inf, _log

def gsl_cdf_pareto_Pinv(P, a, b):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return b
    x = b * _exp(-gsl_sf_log1p(-P) / a if a else _fdiv(-gsl_sf_log1p(-P), a))
    return x

def gsl_cdf_pareto_Qinv(Q, a, b):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return b
    x = b * _exp(-_log(Q) / a if a else _fdiv(-_log(Q), a))
    return x
from ..specfunc.log_.log1p import gsl_sf_log1p
