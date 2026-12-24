"""Translated from interpolation/spline.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _cpy
from .._types import gsl_spline

def gsl_spline_alloc(T, size):
    spline = gsl_spline()
    if spline is None:
        gsl_error('failed to allocate space for spline struct', 8)
        return None
    spline.interp = gsl_interp_alloc(T, size)
    if spline.interp is None:
        gsl_error('failed to allocate space for interp', 8)
        return None
    spline.x = ([0.0] * size, 0)
    if spline.x is None:
        gsl_interp_free(spline.interp)
        gsl_error('failed to allocate space for x', 8)
        return None
    spline.y = ([0.0] * size, 0)
    if spline.y is None:
        gsl_interp_free(spline.interp)
        gsl_error('failed to allocate space for y', 8)
        return None
    spline.size = size
    return spline

def gsl_spline_init(spline, x_array, y_array, size):
    if size != spline.size:
        gsl_error('data must match size of spline object', 4)
        return 4
    _cpy(spline.x, x_array, size)
    _cpy(spline.y, y_array, size)
    status = gsl_interp_init(spline.interp, x_array, y_array, size)
    return status

def gsl_spline_name(spline):
    return gsl_interp_name(spline.interp)

def gsl_spline_min_size(spline):
    return gsl_interp_min_size(spline.interp)

def gsl_spline_free(spline):
    if not spline is not None:
        return
    gsl_interp_free(spline.interp)

def gsl_spline_eval_e(spline, x, a, y):
    return gsl_interp_eval_e(spline.interp, spline.x, spline.y, x, a, y)

def gsl_spline_eval(spline, x, a):
    return gsl_interp_eval(spline.interp, spline.x, spline.y, x, a)

def gsl_spline_eval_deriv_e(spline, x, a, dydx):
    return gsl_interp_eval_deriv_e(spline.interp, spline.x, spline.y, x, a, dydx)

def gsl_spline_eval_deriv(spline, x, a):
    return gsl_interp_eval_deriv(spline.interp, spline.x, spline.y, x, a)

def gsl_spline_eval_deriv2_e(spline, x, a, d2):
    return gsl_interp_eval_deriv2_e(spline.interp, spline.x, spline.y, x, a, d2)

def gsl_spline_eval_deriv2(spline, x, a):
    return gsl_interp_eval_deriv2(spline.interp, spline.x, spline.y, x, a)

def gsl_spline_eval_integ_e(spline, a, b, acc, result):
    return gsl_interp_eval_integ_e(spline.interp, spline.x, spline.y, a, b, acc, result)

def gsl_spline_eval_integ(spline, a, b, acc):
    return gsl_interp_eval_integ(spline.interp, spline.x, spline.y, a, b, acc)
from .._err import gsl_error
from ..interpolation.interp import gsl_interp_alloc, gsl_interp_eval, gsl_interp_eval_deriv, gsl_interp_eval_deriv2, gsl_interp_eval_deriv2_e, gsl_interp_eval_deriv_e, gsl_interp_eval_e, gsl_interp_eval_integ, gsl_interp_eval_integ_e, gsl_interp_free, gsl_interp_init, gsl_interp_min_size, gsl_interp_name
