"""Translated from cdf/gumbel2.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _pow

def gsl_cdf_gumbel2_P(x, a, b):
    if x == 0.0:
        P = 0.0
    else:
        u = _pow(x, a)
        P = _exp(-b / u if u else _fdiv(-b, u))
    return P

def gsl_cdf_gumbel2_Q(x, a, b):
    if x == 0.0:
        Q = 1.0
    else:
        u = _pow(x, a)
        Q = -gsl_sf_expm1(-b / u if u else _fdiv(-b, u))
    return Q
from ..specfunc.exp_.expm1 import gsl_sf_expm1
