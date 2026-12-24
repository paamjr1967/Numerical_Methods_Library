"""Translated from randist/cauchy.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _tan

def gsl_ran_cauchy(r, a):
    while True:
        u = gsl_rng_uniform(r)
        if not u == 0.5:
            break
    return a * _tan(3.141592653589793 * u)

def gsl_ran_cauchy_pdf(x, a):
    u = x / a if a else _fdiv(x, a)
    p = _fdiv(_fdiv(1.0, 3.141592653589793 * a), 1.0 + u * u)
    return p
from ..rng.inline import gsl_rng_uniform
