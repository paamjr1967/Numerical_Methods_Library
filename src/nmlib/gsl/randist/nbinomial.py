"""Translated from randist/nbinomial.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_negative_binomial(r, p, n):
    X = gsl_ran_gamma(r, n, 1.0)
    k = gsl_ran_poisson(r, X * (1.0 - p) / p if p else _fdiv(X * (1.0 - p), p))
    return k

def gsl_ran_negative_binomial_pdf(k, p, n):
    if p == 1.0:
        P = 1.0 if k == 0 else 0.0
    else:
        f = gsl_sf_lngamma(k + n)
        a = gsl_sf_lngamma(n)
        b = gsl_sf_lngamma(k + 1.0)
        P = _exp(f - a - b + n * _log(p) + k * gsl_sf_log1p(-p))
    return P
from ..randist.gamma import gsl_ran_gamma
from ..randist.poisson import gsl_ran_poisson
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
from ..specfunc.log_.log1p import gsl_sf_log1p
