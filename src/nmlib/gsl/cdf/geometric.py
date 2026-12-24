"""Translated from cdf/geometric.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Jason H. Stover.
Copyright (C) 2010 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _nan, _pow

def gsl_cdf_geometric_P(k, p):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if k < 1:
        return 0.0
    q = 1.0 - p
    a = float(k)
    if p < 0.5:
        P = -gsl_sf_expm1(a * gsl_sf_log1p(-p))
    else:
        P = 1.0 - _pow(q, a)
    return P

def gsl_cdf_geometric_Q(k, p):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if k < 1:
        return 1.0
    q = 1.0 - p
    a = float(k)
    if p < 0.5:
        Q = _exp(a * gsl_sf_log1p(-p))
    else:
        Q = _pow(q, a)
    return Q
from .._err import gsl_error
from ..specfunc.exp_.expm1 import gsl_sf_expm1
from ..specfunc.log_.log1p import gsl_sf_log1p
