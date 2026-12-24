"""Translated from randist/pascal.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_ran_pascal(r, p, n):
    k = gsl_ran_negative_binomial(r, p, float(n))
    return k

def gsl_ran_pascal_pdf(k, p, n):
    P = gsl_ran_negative_binomial_pdf(k, p, float(n))
    return P
from ..randist.nbinomial import gsl_ran_negative_binomial, gsl_ran_negative_binomial_pdf
