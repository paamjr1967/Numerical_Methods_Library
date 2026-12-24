"""Translated from randist/logarithmic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _int, _log, _pow

def gsl_ran_logarithmic(r, p):
    c = _log(1.0 - p)
    v = gsl_rng_uniform_pos(r)
    if v >= p:
        return 1
    else:
        u = gsl_rng_uniform_pos(r)
        q = 1.0 - _exp(c * u)
        if v <= q * q:
            x = 1.0 + _fdiv(_log(v), _log(q))
            return _int(x) & 4294967295
        elif v <= q:
            return 2
        else:
            return 1

def gsl_ran_logarithmic_pdf(k, p):
    if k == 0:
        return 0.0
    else:
        P = _fdiv(_fdiv(_pow(p, float(k)), float(k)), _log(_fdiv(1.0, 1.0 - p)))
        return P
from ..rng.inline import gsl_rng_uniform_pos
