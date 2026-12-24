"""Translated from cdf/exponentialinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _log

def gsl_cdf_exponential_Pinv(P, mu):
    x = -mu * gsl_sf_log1p(-P)
    return x

def gsl_cdf_exponential_Qinv(Q, mu):
    x = -mu * _log(Q)
    return x
from ..specfunc.log_.log1p import gsl_sf_log1p
