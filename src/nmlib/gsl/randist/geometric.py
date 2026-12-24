"""Translated from randist/geometric.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _int, _log, _pow

def gsl_ran_geometric(r, p):
    u = gsl_rng_uniform_pos(r)
    if p == 1.0:
        k = 1
    else:
        k = _int(_fdiv(_log(u), _log(1.0 - p)) + 1.0) & 4294967295
    return k

def gsl_ran_geometric_pdf(k, p):
    if k == 0:
        return 0.0
    elif k == 1:
        return p
    else:
        P = p * _pow(1.0 - p, k - 1.0)
        return P
from ..rng.inline import gsl_rng_uniform_pos
