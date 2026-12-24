"""Translated from randist/erlang.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_erlang(r, a, n):
    return gsl_ran_gamma(r, n, a)

def gsl_ran_erlang_pdf(x, a, n):
    if x <= 0.0:
        return 0.0
    else:
        lngamma = gsl_sf_lngamma(n)
        p = _exp((n - 1.0) * _log(x / a if a else _fdiv(x, a)) - (x / a if a else _fdiv(x, a)) - lngamma) / a if a else _fdiv(_exp((n - 1.0) * _log(x / a if a else _fdiv(x, a)) - (x / a if a else _fdiv(x, a)) - lngamma), a)
        return p
from ..randist.gamma import gsl_ran_gamma
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
