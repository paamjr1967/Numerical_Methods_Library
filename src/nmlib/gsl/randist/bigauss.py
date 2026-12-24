"""Translated from randist/bigauss.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt

def gsl_ran_bivariate_gaussian(r, sigma_x, sigma_y, rho, x, y):
    while True:
        u = -1.0 + 2.0 * gsl_rng_uniform(r)
        v = -1.0 + 2.0 * gsl_rng_uniform(r)
        r2 = u * u + v * v
        if not (r2 > 1.0 or r2 == 0.0):
            break
    scale = _sqrt(-2.0 * _log(r2) / r2 if r2 else _fdiv(-2.0 * _log(r2), r2))
    x[0][x[1]] = sigma_x * u * scale
    y[0][y[1]] = sigma_y * (rho * u + _sqrt(1.0 - rho * rho) * v) * scale

def gsl_ran_bivariate_gaussian_pdf(x, y, sigma_x, sigma_y, rho):
    u = x / sigma_x if sigma_x else _fdiv(x, sigma_x)
    v = y / sigma_y if sigma_y else _fdiv(y, sigma_y)
    c = (1.0 - rho) * (1.0 + rho)
    p = _fdiv(1.0, 6.283185307179586 * sigma_x * sigma_y * _sqrt(c)) * _exp(_fdiv(-(u * u - 2.0 * rho * u * v + v * v), 2.0 * c))
    return p
from ..rng.inline import gsl_rng_uniform
