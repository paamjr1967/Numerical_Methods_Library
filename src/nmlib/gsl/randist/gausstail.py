"""Translated from randist/gausstail.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt

def gsl_ran_gaussian_tail(r, a, sigma):
    s = a / sigma if sigma else _fdiv(a, sigma)
    if s < 1.0:
        while True:
            x = gsl_ran_gaussian(r, 1.0)
            if not x < s:
                break
        return x * sigma
    else:
        while True:
            u = gsl_rng_uniform(r)
            while True:
                v = gsl_rng_uniform(r)
                if not v == 0.0:
                    break
            x = _sqrt(s * s - 2.0 * _log(v))
            if not x * u > s:
                break
        return x * sigma

def gsl_ran_gaussian_tail_pdf(x, a, sigma):
    if x < a:
        return 0.0
    else:
        u = x / sigma if sigma else _fdiv(x, sigma)
        f = gsl_sf_erfc(_fdiv(a, _sqrt(2.0) * sigma))
        N = 0.5 * f
        p = _fdiv(1.0, N * _sqrt(6.283185307179586) * sigma) * _exp(-u * u / 2.0)
        return p

def gsl_ran_ugaussian_tail(r, a):
    return gsl_ran_gaussian_tail(r, a, 1.0)

def gsl_ran_ugaussian_tail_pdf(x, a):
    return gsl_ran_gaussian_tail_pdf(x, a, 1.0)
from ..randist.gauss import gsl_ran_gaussian
from ..rng.inline import gsl_rng_uniform
from ..specfunc.erf_.erfc import gsl_sf_erfc
