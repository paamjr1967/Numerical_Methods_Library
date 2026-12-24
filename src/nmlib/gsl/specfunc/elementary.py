"""Translated from specfunc/elementary.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf
from .._types import gsl_sf_result_struct

def gsl_sf_multiply_e(x, y, result):
    ax = abs(x)
    ay = abs(y)
    if x == 0.0 or y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ax <= 1.0 and ay >= 1.0 or (ay <= 1.0 and ax >= 1.0):
        result.val = x * y
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        f = 0.9999999999999996
        min_ = abs(x) if abs(x) < abs(y) else abs(y)
        max_ = abs(x) if abs(x) > abs(y) else abs(y)
        if max_ < 1.2067027136948336e+154 or min_ < (f * 1.7976931348623157e+308 / max_ if max_ else _fdiv(f * 1.7976931348623157e+308, max_)):
            result.val = x * y
            result.err = 4.440892098500626e-16 * abs(result.val)
            if abs(result.val) < 2.2250738585072014e-308:
                gsl_error('underflow', 15)
                return 15
            return 0
        else:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16

def gsl_sf_multiply_err_e(x, dx, y, dy, result):
    status = gsl_sf_multiply_e(x, y, result)
    result.err += abs(dx * y) + abs(dy * x)
    return status

def gsl_sf_multiply(x, y):
    result = gsl_sf_result_struct()
    status = gsl_sf_multiply_e(x, y, result)
    if status != 0:
        gsl_error('gsl_sf_multiply_e(x, y, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
