"""Translated from cdf/lognormal.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _log

def gsl_cdf_lognormal_P(x, zeta, sigma):
    u = (_log(x) - zeta) / sigma if sigma else _fdiv(_log(x) - zeta, sigma)
    P = gsl_cdf_ugaussian_P(u)
    return P

def gsl_cdf_lognormal_Q(x, zeta, sigma):
    u = (_log(x) - zeta) / sigma if sigma else _fdiv(_log(x) - zeta, sigma)
    Q = gsl_cdf_ugaussian_Q(u)
    return Q
from ..cdf.gauss import gsl_cdf_ugaussian_P, gsl_cdf_ugaussian_Q
