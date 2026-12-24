"""Translated from cdf/beta.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough.
GNU General Public License, version 3 or later.
"""

def gsl_cdf_beta_P(x, a, b):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    P = gsl_sf_beta_inc(a, b, x)
    return P

def gsl_cdf_beta_Q(x, a, b):
    if x >= 1.0:
        return 0.0
    if x <= 0.0:
        return 1.0
    Q = gsl_sf_beta_inc_Q(a, b, x)
    return Q
from ..specfunc.gamma_.beta_inc import gsl_sf_beta_inc, gsl_sf_beta_inc_Q
