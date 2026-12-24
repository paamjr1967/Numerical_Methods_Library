"""Translated from cdf/binomial.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Jason H. Stover.
Copyright (C) 2004 Giulio Bottazzi
GNU General Public License, version 3 or later.
"""
from .._rt import _nan

def gsl_cdf_binomial_P(k, p, n):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if k >= n:
        P = 1.0
    else:
        a = float(k) + 1.0
        b = float(n) - k
        P = gsl_cdf_beta_Q(p, a, b)
    return P

def gsl_cdf_binomial_Q(k, p, n):
    if p > 1.0 or p < 0.0:
        gsl_error('p < 0 or p > 1', 1)
        return _nan
    if k >= n:
        Q = 0.0
    else:
        a = float(k) + 1.0
        b = float(n) - k
        Q = gsl_cdf_beta_P(p, a, b)
    return Q
from ..cdf.beta import gsl_cdf_beta_P, gsl_cdf_beta_Q
from .._err import gsl_error
