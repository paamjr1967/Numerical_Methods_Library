"""Translated from cheb/init.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _cos, _fdiv
from .._types import gsl_cheb_series_struct

def gsl_cheb_alloc(order):
    cs = gsl_cheb_series_struct()
    if cs is None:
        gsl_error('failed to allocate gsl_cheb_series struct', 8)
        return None
    cs.order = order
    cs.order_sp = order
    cs.c = ([0.0] * (order + 1), 0)
    if cs.c is None:
        gsl_error('failed to allocate cheb coefficients', 8)
        return None
    cs.f = ([0.0] * (order + 1), 0)
    if cs.f is None:
        gsl_error('failed to allocate cheb function space', 8)
        return None
    return cs

def gsl_cheb_free(cs):
    if not cs is not None:
        return

def gsl_cheb_init(cs, func, a, b):
    if a >= b:
        gsl_error('null function interval [a,b]', 1)
        return 0
    cs.a = a
    cs.b = b
    bma = 0.5 * (cs.b - cs.a)
    bpa = 0.5 * (cs.b + cs.a)
    fac = _fdiv(2.0, cs.order + 1.0)
    for k in range(cs.order + 1):
        y = _cos(_fdiv(3.141592653589793 * (k + 0.5), cs.order + 1))
        cs.f[0][cs.f[1] + k] = func.function(y * bma + bpa, func.params)
    for j in range(cs.order + 1):
        sum = 0.0
        for k in range(cs.order + 1):
            sum += cs.f[0][cs.f[1] + k] * _cos(_fdiv(3.141592653589793 * j * (k + 0.5), cs.order + 1))
        cs.c[0][cs.c[1] + j] = fac * sum
    return 0

def gsl_cheb_order(cs):
    return cs.order

def gsl_cheb_size(cs):
    return cs.order + 1

def gsl_cheb_coeffs(cs):
    return cs.c
from .._err import gsl_error
