"""Translated from cdf/gamma.c of the GNU Scientific Library 2.9.
Copyright (C) 2003 Jason Stover.
Author: J. Stover
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cdf_gamma_P(x, a, b):
    y = x / b if b else _fdiv(x, b)
    if x <= 0.0:
        return 0.0
    return gsl_sf_gamma_inc_P(a, y)

def gsl_cdf_gamma_Q(x, a, b):
    y = x / b if b else _fdiv(x, b)
    if x <= 0.0:
        return 1.0
    return gsl_sf_gamma_inc_Q(a, y)
from ..specfunc.gamma_.gamma_inc import gsl_sf_gamma_inc_P, gsl_sf_gamma_inc_Q
