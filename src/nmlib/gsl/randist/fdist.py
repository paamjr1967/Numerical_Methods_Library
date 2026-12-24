"""Translated from randist/fdist.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2010 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_fdist(r, nu1, nu2):
    Y1 = gsl_ran_gamma(r, nu1 / 2.0, 2.0)
    Y2 = gsl_ran_gamma(r, nu2 / 2.0, 2.0)
    f = _fdiv(Y1 * nu2, Y2 * nu1)
    return f

def gsl_ran_fdist_pdf(x, nu1, nu2):
    if x < 0.0:
        return 0.0
    else:
        lglg = nu1 / 2.0 * _log(nu1) + nu2 / 2.0 * _log(nu2)
        lg12 = gsl_sf_lngamma((nu1 + nu2) / 2.0)
        lg1 = gsl_sf_lngamma(nu1 / 2.0)
        lg2 = gsl_sf_lngamma(nu2 / 2.0)
        p = _exp(lglg + lg12 - lg1 - lg2 + (nu1 / 2.0 - 1.0) * _log(x) - (nu1 + nu2) / 2.0 * _log(nu2 + nu1 * x))
        return p
from ..randist.gamma import gsl_ran_gamma
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
