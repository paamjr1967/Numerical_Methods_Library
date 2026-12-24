"""Translated from randist/gamma.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor, _int, _log, _pow, _sqrt, _tan

def gsl_ran_gamma_knuth(r, a, b):
    na = _int(_floor(a)) & 4294967295
    if a >= 4294967295.0:
        return b * (gamma_large(r, _floor(a)) + gamma_frac(r, a - _floor(a)))
    elif a == na:
        return b * gsl_ran_gamma_int(r, na)
    elif na == 0:
        return b * gamma_frac(r, a)
    else:
        return b * (gsl_ran_gamma_int(r, na) + gamma_frac(r, a - na))

def gsl_ran_gamma_int(r, a):
    if a < 12:
        prod = 1.0
        for i in range(a):
            prod *= gsl_rng_uniform_pos(r)
        return -_log(prod)
    else:
        return gamma_large(r, float(a))

def gamma_large(r, a):
    sqa = _sqrt(2.0 * a - 1.0)
    while True:
        while True:
            y = _tan(3.141592653589793 * gsl_rng_uniform(r))
            x = sqa * y + a - 1.0
            if not x <= 0.0:
                break
        v = gsl_rng_uniform(r)
        if not v > (1.0 + y * y) * _exp((a - 1.0) * _log(_fdiv(x, a - 1.0)) - sqa * y):
            break
    return x

def gamma_frac(r, a):
    if a == 0.0:
        return 0.0
    p = _fdiv(2.718281828459045, a + 2.718281828459045)
    while True:
        u = gsl_rng_uniform(r)
        v = gsl_rng_uniform_pos(r)
        if u < p:
            x = _exp((1.0 / a if a else _fdiv(1.0, a)) * _log(v))
            q = _exp(-x)
        else:
            x = 1.0 - _log(v)
            q = _exp((a - 1.0) * _log(x))
        if not gsl_rng_uniform(r) >= q:
            break
    return x

def gsl_ran_gamma_pdf(x, a, b):
    if x < 0.0:
        return 0.0
    elif x == 0.0:
        if a == 1.0:
            return 1.0 / b if b else _fdiv(1.0, b)
        else:
            return 0.0
    elif a == 1.0:
        return _exp(-x / b if b else _fdiv(-x, b)) / b if b else _fdiv(_exp(-x / b if b else _fdiv(-x, b)), b)
    else:
        lngamma = gsl_sf_lngamma(a)
        p = _exp((a - 1.0) * _log(x / b if b else _fdiv(x, b)) - (x / b if b else _fdiv(x, b)) - lngamma) / b if b else _fdiv(_exp((a - 1.0) * _log(x / b if b else _fdiv(x, b)) - (x / b if b else _fdiv(x, b)) - lngamma), b)
        return p

def gsl_ran_gamma_mt(r, a, b):
    return gsl_ran_gamma(r, a, b)

def gsl_ran_gamma(r, a, b):
    if a < 1.0:
        u = gsl_rng_uniform_pos(r)
        return gsl_ran_gamma(r, 1.0 + a, b) * _pow(u, 1.0 / a if a else _fdiv(1.0, a))
    d = a - 0.3333333333333333
    c = _fdiv(0.3333333333333333, _sqrt(d))
    while True:
        while True:
            x = gsl_ran_gaussian_ziggurat(r, 1.0)
            v = 1.0 + c * x
            if not v <= 0.0:
                break
        v = v * v * v
        u = gsl_rng_uniform_pos(r)
        if u < 1.0 - 0.0331 * x * x * x * x:
            break
        if _log(u) < 0.5 * x * x + d * (1.0 - v + _log(v)):
            break
    return b * d * v
from ..randist.gausszig import gsl_ran_gaussian_ziggurat
from ..rng.inline import gsl_rng_uniform, gsl_rng_uniform_pos
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
