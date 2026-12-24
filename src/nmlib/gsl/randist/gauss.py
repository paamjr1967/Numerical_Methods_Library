"""Translated from randist/gauss.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2006, 2007 James Theiler, Brian Gough
Copyright (C) 2006 Charles Karney
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt

def gsl_ran_gaussian(r, sigma):
    while True:
        x = -1.0 + 2.0 * gsl_rng_uniform_pos(r)
        y = -1.0 + 2.0 * gsl_rng_uniform_pos(r)
        r2 = x * x + y * y
        if not (r2 > 1.0 or r2 == 0.0):
            break
    return sigma * y * _sqrt(-2.0 * _log(r2) / r2 if r2 else _fdiv(-2.0 * _log(r2), r2))

def gsl_ran_gaussian_ratio_method(r, sigma):
    s = 0.449871
    t = -0.386595
    a = 0.196
    b = 0.25472
    r1 = 0.27597
    r2 = 0.27846
    while True:
        u = 1.0 - gsl_rng_uniform(r)
        v = gsl_rng_uniform(r) - 0.5
        v *= 1.7156
        x = u - s
        y = abs(v) - t
        Q = x * x + y * (a * y - b * x)
        if not (Q >= r1 and (Q > r2 or v * v > -4.0 * u * u * _log(u))):
            break
    return sigma * (v / u if u else _fdiv(v, u))

def gsl_ran_gaussian_pdf(x, sigma):
    u = _fdiv(x, abs(sigma))
    p = _fdiv(1.0, _sqrt(6.283185307179586) * abs(sigma)) * _exp(-u * u / 2.0)
    return p

def gsl_ran_ugaussian(r):
    return gsl_ran_gaussian(r, 1.0)

def gsl_ran_ugaussian_ratio_method(r):
    return gsl_ran_gaussian_ratio_method(r, 1.0)

def gsl_ran_ugaussian_pdf(x):
    return gsl_ran_gaussian_pdf(x, 1.0)
from ..rng.inline import gsl_rng_uniform, gsl_rng_uniform_pos
