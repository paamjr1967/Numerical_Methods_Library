"""Translated from randist/chisq.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _log

def gsl_ran_chisq(r, nu):
    chisq = 2.0 * gsl_ran_gamma(r, nu / 2.0, 1.0)
    return chisq

def gsl_ran_chisq_pdf(x, nu):
    if x < 0.0:
        return 0.0
    elif nu == 2.0:
        return _exp(-x / 2.0) / 2.0
    else:
        lngamma = gsl_sf_lngamma(nu / 2.0)
        p = _exp((nu / 2.0 - 1.0) * _log(x / 2.0) - x / 2.0 - lngamma) / 2.0
        return p
from ..randist.gamma import gsl_ran_gamma
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
