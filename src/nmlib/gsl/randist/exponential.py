"""Translated from randist/exponential.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv

def gsl_ran_exponential(r, mu):
    u = gsl_rng_uniform(r)
    return -mu * gsl_sf_log1p(-u)

def gsl_ran_exponential_pdf(x, mu):
    if x < 0.0:
        return 0.0
    else:
        p = _exp(-x / mu if mu else _fdiv(-x, mu)) / mu if mu else _fdiv(_exp(-x / mu if mu else _fdiv(-x, mu)), mu)
        return p
from ..rng.inline import gsl_rng_uniform
from ..specfunc.log_.log1p import gsl_sf_log1p
