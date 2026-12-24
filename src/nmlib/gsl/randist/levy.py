"""Translated from randist/levy.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _atan, _cos, _fdiv, _log, _pow, _sin, _sqrt, _tan

def gsl_ran_levy(r, c, alpha):
    u = 3.141592653589793 * (gsl_rng_uniform_pos(r) - 0.5)
    if alpha == 1.0:
        t = _tan(u)
        return c * t
    while True:
        v = gsl_ran_exponential(r, 1.0)
        if not v == 0.0:
            break
    if alpha == 2.0:
        t = 2.0 * _sin(u) * _sqrt(v)
        return c * t
    t = _fdiv(_sin(alpha * u), _pow(_cos(u), 1.0 / alpha if alpha else _fdiv(1.0, alpha)))
    s = _pow(_cos((1.0 - alpha) * u) / v if v else _fdiv(_cos((1.0 - alpha) * u), v), (1.0 - alpha) / alpha if alpha else _fdiv(1.0 - alpha, alpha))
    return c * t * s

def gsl_ran_levy_skew(r, c, alpha, beta):
    if beta == 0.0:
        return gsl_ran_levy(r, c, alpha)
    V = 3.141592653589793 * (gsl_rng_uniform_pos(r) - 0.5)
    while True:
        W = gsl_ran_exponential(r, 1.0)
        if not W == 0.0:
            break
    if alpha == 1.0:
        X = ((1.5707963267948966 + beta * V) * _tan(V) - beta * _log(_fdiv(1.5707963267948966 * W * _cos(V), 1.5707963267948966 + beta * V))) / 1.5707963267948966
        return c * (X + beta * _log(c) / 1.5707963267948966)
    else:
        t = beta * _tan(1.5707963267948966 * alpha)
        B = _atan(t) / alpha if alpha else _fdiv(_atan(t), alpha)
        S = _pow(1.0 + t * t, _fdiv(1.0, 2.0 * alpha))
        X = _fdiv(S * _sin(alpha * (V + B)), _pow(_cos(V), 1.0 / alpha if alpha else _fdiv(1.0, alpha))) * _pow(_cos(V - alpha * (V + B)) / W if W else _fdiv(_cos(V - alpha * (V + B)), W), (1.0 - alpha) / alpha if alpha else _fdiv(1.0 - alpha, alpha))
        return c * X
from ..randist.exponential import gsl_ran_exponential
from ..rng.inline import gsl_rng_uniform_pos
