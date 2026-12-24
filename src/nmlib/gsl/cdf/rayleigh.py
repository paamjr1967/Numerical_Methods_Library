"""Translated from cdf/rayleigh.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv

def gsl_cdf_rayleigh_P(x, sigma):
    u = x / sigma if sigma else _fdiv(x, sigma)
    P = -gsl_sf_expm1(-u * u / 2.0)
    return P

def gsl_cdf_rayleigh_Q(x, sigma):
    u = x / sigma if sigma else _fdiv(x, sigma)
    Q = _exp(-u * u / 2.0)
    return Q
from ..specfunc.exp_.expm1 import gsl_sf_expm1
