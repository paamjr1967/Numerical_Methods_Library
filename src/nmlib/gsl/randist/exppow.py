"""Translated from randist/exppow.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2006, 2007 James Theiler, Brian Gough
Copyright (C) 2006 Giulio Bottazzi
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _pow, _sqrt

def gsl_ran_exppow(r, a, b):
    if b < 1.0 or b > 4.0:
        u = gsl_rng_uniform(r)
        v = gsl_ran_gamma(r, 1.0 / b if b else _fdiv(1.0, b), 1.0)
        z = a * _pow(v, 1.0 / b if b else _fdiv(1.0, b))
        if u > 0.5:
            return z
        else:
            return -z
    elif b == 1.0:
        return gsl_ran_laplace(r, a)
    elif b < 2.0:
        B = _pow(1.0 / b if b else _fdiv(1.0, b), 1.0 / b if b else _fdiv(1.0, b))
        while True:
            x = gsl_ran_laplace(r, B)
            u = gsl_rng_uniform_pos(r)
            h = -_pow(abs(x), b) + (abs(x) / B if B else _fdiv(abs(x), B)) - 1.0 + (1.0 / b if b else _fdiv(1.0, b))
            if not _log(u) > h:
                break
        return a * x
    elif b == 2.0:
        return gsl_ran_gaussian(r, _fdiv(a, _sqrt(2.0)))
    else:
        B = _pow(1.0 / b if b else _fdiv(1.0, b), 1.0 / b if b else _fdiv(1.0, b))
        while True:
            x = gsl_ran_gaussian(r, B)
            u = gsl_rng_uniform_pos(r)
            h = -_pow(abs(x), b) + _fdiv(x * x, 2.0 * B * B) + (1.0 / b if b else _fdiv(1.0, b)) - 0.5
            if not _log(u) > h:
                break
        return a * x

def gsl_ran_exppow_pdf(x, a, b):
    lngamma = gsl_sf_lngamma(1.0 + (1.0 / b if b else _fdiv(1.0, b)))
    p = _fdiv(1.0, 2.0 * a) * _exp(-_pow(abs(x / a if a else _fdiv(x, a)), b) - lngamma)
    return p
from ..randist.gamma import gsl_ran_gamma
from ..randist.gauss import gsl_ran_gaussian
from ..randist.laplace import gsl_ran_laplace
from ..rng.inline import gsl_rng_uniform, gsl_rng_uniform_pos
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
