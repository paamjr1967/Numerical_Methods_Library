"""Translated from randist/pareto.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow

def gsl_ran_pareto(r, a, b):
    x = gsl_rng_uniform_pos(r)
    z = _pow(x, -1.0 / a if a else _fdiv(-1.0, a))
    return b * z

def gsl_ran_pareto_pdf(x, a, b):
    if x >= b:
        p = _fdiv(a / b if b else _fdiv(a, b), _pow(x / b if b else _fdiv(x, b), a + 1.0))
        return p
    else:
        return 0.0
from ..rng.inline import gsl_rng_uniform_pos
