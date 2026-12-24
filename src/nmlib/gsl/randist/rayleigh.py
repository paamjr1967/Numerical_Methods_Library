"""Translated from randist/rayleigh.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt

def gsl_ran_rayleigh(r, sigma):
    u = gsl_rng_uniform_pos(r)
    return sigma * _sqrt(-2.0 * _log(u))

def gsl_ran_rayleigh_pdf(x, sigma):
    if x < 0.0:
        return 0.0
    else:
        u = x / sigma if sigma else _fdiv(x, sigma)
        p = (u / sigma if sigma else _fdiv(u, sigma)) * _exp(-u * u / 2.0)
        return p

def gsl_ran_rayleigh_tail(r, a, sigma):
    u = gsl_rng_uniform_pos(r)
    return _sqrt(a * a - 2.0 * sigma * sigma * _log(u))

def gsl_ran_rayleigh_tail_pdf(x, a, sigma):
    if x < a:
        return 0.0
    else:
        u = x / sigma if sigma else _fdiv(x, sigma)
        v = a / sigma if sigma else _fdiv(a, sigma)
        p = (u / sigma if sigma else _fdiv(u, sigma)) * _exp((v + u) * (v - u) / 2.0)
        return p
from ..rng.inline import gsl_rng_uniform_pos
