"""Translated from cdf/chisqinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_cdf_chisq_Pinv(P, nu):
    return gsl_cdf_gamma_Pinv(P, nu / 2.0, 2.0)

def gsl_cdf_chisq_Qinv(Q, nu):
    return gsl_cdf_gamma_Qinv(Q, nu / 2.0, 2.0)
from ..cdf.gammainv import gsl_cdf_gamma_Pinv, gsl_cdf_gamma_Qinv
