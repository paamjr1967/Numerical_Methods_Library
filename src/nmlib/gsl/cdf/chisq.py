"""Translated from cdf/chisq.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_cdf_chisq_P(x, nu):
    return gsl_cdf_gamma_P(x, nu / 2.0, 2.0)

def gsl_cdf_chisq_Q(x, nu):
    return gsl_cdf_gamma_Q(x, nu / 2.0, 2.0)
from ..cdf.gamma import gsl_cdf_gamma_P, gsl_cdf_gamma_Q
