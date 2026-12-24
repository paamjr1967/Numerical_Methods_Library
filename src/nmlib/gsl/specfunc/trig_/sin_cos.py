"""Translated from specfunc/trig/sin_cos.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _cos, _nan, _sin
from ..._types import gsl_sf_result_struct

def gsl_sf_sin_e(x, result):
    if not gsl_finite(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    result.val = _sin(x)
    result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_cos_e(x, result):
    if not gsl_finite(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    result.val = _cos(x)
    result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_sin_err_e(x, dx, result):
    stat_s = gsl_sf_sin_e(x, result)
    result.err += abs(_cos(x) * dx)
    result.err += 2.220446049250313e-16 * abs(result.val)
    return stat_s

def gsl_sf_cos_err_e(x, dx, result):
    stat_c = gsl_sf_cos_e(x, result)
    result.err += abs(_sin(x) * dx)
    result.err += 2.220446049250313e-16 * abs(result.val)
    return stat_c

def gsl_sf_sin(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_sin_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_sin_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_cos(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_cos_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_cos_e(x, &result)', status)
        return result.val
    return result.val
from ..._err import gsl_error
from ...sys.infnan import gsl_finite
