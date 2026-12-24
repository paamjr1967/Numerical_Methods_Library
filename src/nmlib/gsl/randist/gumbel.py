"""Translated from randist/gumbel.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _pow

def gsl_ran_gumbel1(r, a, b):
    x = gsl_rng_uniform_pos(r)
    z = (_log(b) - _log(-_log(x))) / a if a else _fdiv(_log(b) - _log(-_log(x)), a)
    return z

def gsl_ran_gumbel1_pdf(x, a, b):
    p = a * b * _exp(-(b * _exp(-a * x) + a * x))
    return p

def gsl_ran_gumbel2(r, a, b):
    x = gsl_rng_uniform_pos(r)
    z = _pow(_fdiv(-b, _log(x)), 1.0 / a if a else _fdiv(1.0, a))
    return z

def gsl_ran_gumbel2_pdf(x, a, b):
    if x <= 0.0:
        return 0.0
    else:
        p = b * a * _pow(x, -(a + 1.0)) * _exp(-b * _pow(x, -a))
        return p
from ..rng.inline import gsl_rng_uniform_pos
