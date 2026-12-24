"""Translated from cdf/gumbel1.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _log

def gsl_cdf_gumbel1_P(x, a, b):
    u = a * x - _log(b)
    P = _exp(-_exp(-u))
    return P

def gsl_cdf_gumbel1_Q(x, a, b):
    u = a * x - _log(b)
    P = _exp(-_exp(-u))
    if P < 0.5:
        Q = 1.0 - P
    else:
        Q = -gsl_sf_expm1(-_exp(-u))
    return Q
from ..specfunc.exp_.expm1 import gsl_sf_expm1
