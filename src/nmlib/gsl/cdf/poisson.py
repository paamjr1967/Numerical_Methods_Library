"""Translated from cdf/poisson.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _nan

def gsl_cdf_poisson_P(k, mu):
    if mu <= 0.0:
        gsl_error('mu <= 0', 1)
        return _nan
    a = float(k) + 1.0
    P = gsl_cdf_gamma_Q(mu, a, 1.0)
    return P

def gsl_cdf_poisson_Q(k, mu):
    if mu <= 0.0:
        gsl_error('mu <= 0', 1)
        return _nan
    a = float(k) + 1.0
    Q = gsl_cdf_gamma_P(mu, a, 1.0)
    return Q
from ..cdf.gamma import gsl_cdf_gamma_P, gsl_cdf_gamma_Q
from .._err import gsl_error
