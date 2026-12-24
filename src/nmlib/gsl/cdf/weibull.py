"""Translated from cdf/weibull.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _pow

def gsl_cdf_weibull_P(x, a, b):
    P = -gsl_sf_expm1(-_pow(x / a if a else _fdiv(x, a), b))
    return P

def gsl_cdf_weibull_Q(x, a, b):
    Q = _exp(-_pow(x / a if a else _fdiv(x, a), b))
    return Q
from ..specfunc.exp_.expm1 import gsl_sf_expm1
