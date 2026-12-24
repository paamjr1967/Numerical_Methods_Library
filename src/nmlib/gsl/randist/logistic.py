"""Translated from randist/logistic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_logistic(r, a):
    while True:
        x = gsl_rng_uniform_pos(r)
        if not x == 1.0:
            break
    z = _log(_fdiv(x, 1.0 - x))
    return a * z

def gsl_ran_logistic_pdf(x, a):
    u = _exp(-abs(x) / a if a else _fdiv(-abs(x), a))
    p = _fdiv(u, abs(a) * (1.0 + u) * (1.0 + u))
    return p
from ..rng.inline import gsl_rng_uniform_pos
