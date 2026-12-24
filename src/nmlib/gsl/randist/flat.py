"""Translated from randist/flat.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_ran_flat(r, a, b):
    u = gsl_rng_uniform(r)
    return a * (1.0 - u) + b * u

def gsl_ran_flat_pdf(x, a, b):
    if x < b and x >= a:
        return _fdiv(1.0, b - a)
    else:
        return 0.0
from ..rng.inline import gsl_rng_uniform
