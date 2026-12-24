"""Translated from cdf/exppow.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Giulio Bottazzi
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow

def gsl_cdf_exppow_P(x, a, b):
    u = x / a if a else _fdiv(x, a)
    if u < 0.0:
        P = 0.5 * gsl_sf_gamma_inc_Q(1.0 / b if b else _fdiv(1.0, b), _pow(-u, b))
        return P
    else:
        P = 0.5 * (1.0 + gsl_sf_gamma_inc_P(1.0 / b if b else _fdiv(1.0, b), _pow(u, b)))
        return P

def gsl_cdf_exppow_Q(x, a, b):
    u = x / a if a else _fdiv(x, a)
    if u < 0.0:
        Q = 0.5 * (1.0 + gsl_sf_gamma_inc_P(1.0 / b if b else _fdiv(1.0, b), _pow(-u, b)))
        return Q
    else:
        Q = 0.5 * gsl_sf_gamma_inc_Q(1.0 / b if b else _fdiv(1.0, b), _pow(u, b))
        return Q
from ..specfunc.gamma_.gamma_inc import gsl_sf_gamma_inc_P, gsl_sf_gamma_inc_Q
