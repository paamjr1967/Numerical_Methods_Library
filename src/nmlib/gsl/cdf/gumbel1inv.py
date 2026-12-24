"""Translated from cdf/gumbel1inv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _log

def gsl_cdf_gumbel1_Pinv(P, a, b):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return -_inf
    x = _log(_fdiv(-b, _log(P))) / a if a else _fdiv(_log(_fdiv(-b, _log(P))), a)
    return x

def gsl_cdf_gumbel1_Qinv(Q, a, b):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return -_inf
    x = _log(_fdiv(-b, gsl_sf_log1p(-Q))) / a if a else _fdiv(_log(_fdiv(-b, gsl_sf_log1p(-Q))), a)
    return x
from ..specfunc.log_.log1p import gsl_sf_log1p
