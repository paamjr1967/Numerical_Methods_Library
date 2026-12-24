"""Translated from cdf/pareto.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow

def gsl_cdf_pareto_P(x, a, b):
    if x < b:
        P = 0.0
    else:
        P = 1.0 - _pow(b / x if x else _fdiv(b, x), a)
    return P

def gsl_cdf_pareto_Q(x, a, b):
    if x < b:
        Q = 1.0
    else:
        Q = _pow(b / x if x else _fdiv(b, x), a)
    return Q
