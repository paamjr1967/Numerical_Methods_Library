"""Translated from cdf/fdist.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Przemyslaw Sliwa and Jason H. Stover.
Copyright (C) 2006, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cdf_fdist_P(x, nu1, nu2):
    r = nu2 / nu1 if nu1 else _fdiv(nu2, nu1)
    if x < r:
        u = _fdiv(x, r + x)
        P = gsl_sf_beta_inc(nu1 / 2.0, nu2 / 2.0, u)
    else:
        u = _fdiv(r, r + x)
        P = gsl_sf_beta_inc_Q(nu2 / 2.0, nu1 / 2.0, u)
    return P

def gsl_cdf_fdist_Q(x, nu1, nu2):
    r = nu2 / nu1 if nu1 else _fdiv(nu2, nu1)
    if x < r:
        u = _fdiv(x, r + x)
        Q = gsl_sf_beta_inc_Q(nu1 / 2.0, nu2 / 2.0, u)
    else:
        u = _fdiv(r, r + x)
        Q = gsl_sf_beta_inc(nu2 / 2.0, nu1 / 2.0, u)
    return Q
from ..specfunc.gamma_.beta_inc import gsl_sf_beta_inc, gsl_sf_beta_inc_Q
