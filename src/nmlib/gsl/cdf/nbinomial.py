"""Translated from cdf/nbinomial.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _nan

def gsl_cdf_negative_binomial_P(k, p, n):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if n < 0.0:
        gsl_error('n < 0', 1)
        return _nan
    a = n
    b = float(k) + 1.0
    P = gsl_cdf_beta_P(p, a, b)
    return P

def gsl_cdf_negative_binomial_Q(k, p, n):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if n < 0.0:
        gsl_error('n < 0', 1)
        return _nan
    a = n
    b = float(k) + 1.0
    Q = gsl_cdf_beta_Q(p, a, b)
    return Q
from ..cdf.beta import gsl_cdf_beta_P, gsl_cdf_beta_Q
from .._err import gsl_error
