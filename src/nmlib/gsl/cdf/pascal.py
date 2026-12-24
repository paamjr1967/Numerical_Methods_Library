"""Translated from cdf/pascal.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_cdf_pascal_P(k, p, n):
    P = gsl_cdf_negative_binomial_P(k, p, float(n))
    return P

def gsl_cdf_pascal_Q(k, p, n):
    Q = gsl_cdf_negative_binomial_Q(k, p, float(n))
    return Q
from ..cdf.nbinomial import gsl_cdf_negative_binomial_P, gsl_cdf_negative_binomial_Q
