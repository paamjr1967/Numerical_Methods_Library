"""Translated from cdf/exponential.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv

def gsl_cdf_exponential_P(x, mu):
    if x < 0.0:
        return 0.0
    else:
        P = -gsl_sf_expm1(-x / mu if mu else _fdiv(-x, mu))
        return P

def gsl_cdf_exponential_Q(x, mu):
    if x < 0.0:
        return 1.0
    else:
        Q = _exp(-x / mu if mu else _fdiv(-x, mu))
        return Q
from ..specfunc.exp_.expm1 import gsl_sf_expm1
