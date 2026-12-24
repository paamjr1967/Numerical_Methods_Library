"""Translated from randist/bernoulli.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_ran_bernoulli(r, p):
    u = gsl_rng_uniform(r)
    if u < p:
        return 1
    else:
        return 0

def gsl_ran_bernoulli_pdf(k, p):
    if k == 0:
        return 1.0 - p
    elif k == 1:
        return p
    else:
        return 0.0
from ..rng.inline import gsl_rng_uniform
