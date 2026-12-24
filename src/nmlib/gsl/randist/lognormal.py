"""Translated from randist/lognormal.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt

def gsl_ran_lognormal(r, zeta, sigma):
    while True:
        u = -1.0 + 2.0 * gsl_rng_uniform(r)
        v = -1.0 + 2.0 * gsl_rng_uniform(r)
        r2 = u * u + v * v
        if not (r2 > 1.0 or r2 == 0.0):
            break
    normal = u * _sqrt(-2.0 * _log(r2) / r2 if r2 else _fdiv(-2.0 * _log(r2), r2))
    z = _exp(sigma * normal + zeta)
    return z

def gsl_ran_lognormal_pdf(x, zeta, sigma):
    if x <= 0.0:
        return 0.0
    else:
        u = (_log(x) - zeta) / sigma if sigma else _fdiv(_log(x) - zeta, sigma)
        p = _fdiv(1.0, x * abs(sigma) * _sqrt(6.283185307179586)) * _exp(-(u * u) / 2.0)
        return p
from ..rng.inline import gsl_rng_uniform
