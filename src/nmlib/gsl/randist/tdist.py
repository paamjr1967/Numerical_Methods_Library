"""Translated from randist/tdist.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _pow, _sqrt

def gsl_ran_tdist(r, nu):
    if nu <= 2.0:
        Y1 = gsl_ran_ugaussian(r)
        Y2 = gsl_ran_chisq(r, nu)
        t = _fdiv(Y1, _sqrt(Y2 / nu if nu else _fdiv(Y2, nu)))
        return t
    else:
        while True:
            Y1 = gsl_ran_ugaussian(r)
            Y2 = gsl_ran_exponential(r, _fdiv(1.0, nu / 2.0 - 1.0))
            Z = _fdiv(Y1 * Y1, nu - 2.0)
            if not (1.0 - Z < 0.0 or _exp(-Y2 - Z) > 1.0 - Z):
                break
        t = _fdiv(Y1, _sqrt((1.0 - (2.0 / nu if nu else _fdiv(2.0, nu))) * (1.0 - Z)))
        return t

def gsl_ran_tdist_pdf(x, nu):
    lg1 = gsl_sf_lngamma(nu / 2.0)
    lg2 = gsl_sf_lngamma((nu + 1.0) / 2.0)
    p = _fdiv(_exp(lg2 - lg1), _sqrt(3.141592653589793 * nu)) * _pow(1.0 + (x * x / nu if nu else _fdiv(x * x, nu)), -(nu + 1.0) / 2.0)
    return p
from ..randist.chisq import gsl_ran_chisq
from ..randist.exponential import gsl_ran_exponential
from ..randist.gauss import gsl_ran_ugaussian
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
