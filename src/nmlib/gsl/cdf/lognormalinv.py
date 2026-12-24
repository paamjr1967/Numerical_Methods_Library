"""Translated from cdf/lognormalinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _inf

def gsl_cdf_lognormal_Pinv(P, zeta, sigma):
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return 0.0
    u = gsl_cdf_ugaussian_Pinv(P)
    x = _exp(zeta + sigma * u)
    return x

def gsl_cdf_lognormal_Qinv(Q, zeta, sigma):
    if Q == 0.0:
        return _inf
    elif Q == 1.0:
        return 0.0
    u = gsl_cdf_ugaussian_Qinv(Q)
    x = _exp(zeta + sigma * u)
    return x
from ..cdf.gaussinv import gsl_cdf_ugaussian_Pinv, gsl_cdf_ugaussian_Qinv
