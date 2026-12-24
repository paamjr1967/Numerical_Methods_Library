"""Translated from cdf/flat.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cdf_flat_P(x, a, b):
    if x < a:
        P = 0.0
    elif x > b:
        P = 1.0
    else:
        P = _fdiv(x - a, b - a)
    return P

def gsl_cdf_flat_Q(x, a, b):
    if x < a:
        Q = 1.0
    elif x > b:
        Q = 0.0
    else:
        Q = _fdiv(b - x, b - a)
    return Q
