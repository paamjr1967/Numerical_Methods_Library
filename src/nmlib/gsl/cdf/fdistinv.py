"""Translated from cdf/fdistinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Przemyslaw Sliwa and Jason H. Stover.
Copyright (C) 2006, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _nan

def gsl_cdf_fdist_Pinv(P, nu1, nu2):
    if not (P >= 0.0 and P <= 1.0):
        gsl_error('P must be in range 0 <= P <= 1', 1)
        return _nan
    if not nu1 > 0.0:
        gsl_error('nu1 must be positive', 1)
        return _nan
    if not nu2 > 0.0:
        gsl_error('nu2 must be positive', 1)
        return _nan
    y = gsl_cdf_beta_Pinv(P, nu1 / 2.0, nu2 / 2.0)
    if y <= 0.5:
        result = _fdiv(nu2 * y, nu1 * (1.0 - y))
    else:
        w = gsl_cdf_beta_Qinv(P, nu2 / 2.0, nu1 / 2.0)
        result = _fdiv(nu2 * (1.0 - w), nu1 * w)
    return result

def gsl_cdf_fdist_Qinv(Q, nu1, nu2):
    if not (Q >= 0.0 and Q <= 1.0):
        gsl_error('Q must be in range 0 <= Q <= 1', 1)
        return _nan
    if not nu1 > 0.0:
        gsl_error('nu1 must be positive', 1)
        return _nan
    if not nu2 > 0.0:
        gsl_error('nu2 must be positive', 1)
        return _nan
    y = gsl_cdf_beta_Qinv(Q, nu1 / 2.0, nu2 / 2.0)
    if y <= 0.5:
        result = _fdiv(nu2 * y, nu1 * (1.0 - y))
    else:
        w = gsl_cdf_beta_Pinv(Q, nu2 / 2.0, nu1 / 2.0)
        result = _fdiv(nu2 * (1.0 - w), nu1 * w)
    return result
from ..cdf.betainv import gsl_cdf_beta_Pinv, gsl_cdf_beta_Qinv
from .._err import gsl_error
