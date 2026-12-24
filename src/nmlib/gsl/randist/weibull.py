"""Translated from randist/weibull.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _pow

def gsl_ran_weibull(r, a, b):
    x = gsl_rng_uniform_pos(r)
    z = _pow(-_log(x), 1.0 / b if b else _fdiv(1.0, b))
    return a * z

def gsl_ran_weibull_pdf(x, a, b):
    if x < 0.0:
        return 0.0
    elif x == 0.0:
        if b == 1.0:
            return 1.0 / a if a else _fdiv(1.0, a)
        else:
            return 0.0
    elif b == 1.0:
        return _exp(-x / a if a else _fdiv(-x, a)) / a if a else _fdiv(_exp(-x / a if a else _fdiv(-x, a)), a)
    else:
        p = (b / a if a else _fdiv(b, a)) * _exp(-_pow(x / a if a else _fdiv(x, a), b) + (b - 1.0) * _log(x / a if a else _fdiv(x, a)))
        return p
from ..rng.inline import gsl_rng_uniform_pos
