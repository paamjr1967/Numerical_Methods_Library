"""Translated from randist/laplace.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_laplace(r, a):
    while True:
        u = 2.0 * gsl_rng_uniform(r) - 1.0
        if not u == 0.0:
            break
    if u < 0.0:
        return a * _log(-u)
    else:
        return -a * _log(u)

def gsl_ran_laplace_pdf(x, a):
    p = _fdiv(1.0, 2.0 * a) * _exp(-abs(x) / a if a else _fdiv(-abs(x), a))
    return p
from ..rng.inline import gsl_rng_uniform
