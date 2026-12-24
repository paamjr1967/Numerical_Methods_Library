"""Translated from specfunc/sincos_pi.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Gerard Jungman, Konrad Griessinger (konradg@gmx.net)
GNU General Public License, version 3 or later.
"""
from .._rt import _cos, _fmod, _modf, _nan, _sin
from .._types import gsl_sf_result_struct

def sin_pi_taylor(x, result):
    result.val = 0.0
    result.err = 0.0
    if 16.0 * abs(x) < 1.0:
        y = 3.141592653589793 * x
        a = y * y
        result.val = y * (1.0 - a * (1.0 - a * (1.0 - a * (1.0 - a * (1.0 - a / 110.0) / 72.0) / 42.0) / 20.0) / 6.0)
    else:
        result.val = _sin(3.141592653589793 * x)
    result.err = 2.220446049250313e-16 * abs(result.val)
    return 0

def cos_pi_taylor(x, result):
    result.val = 0.0
    result.err = 0.0
    if 20.0 * abs(x) < 1.0:
        y = 3.141592653589793 * x
        a = y * y
        result.val = 1.0 - 0.5 * a * (1.0 - a * (1.0 - a * (1.0 - a * (1.0 - a / 90.0) / 56.0) / 30.0) / 12.0)
    else:
        result.val = _cos(3.141592653589793 * x)
    result.err = 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_sin_pi_e(x, result):
    intx = [0.0]
    fracx = 0.0
    sign = 1
    if not gsl_finite(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    result.val = 0.0
    result.err = 0.0
    fracx = _modf(x, (intx, 0))
    if fracx == 0.0:
        return 0
    if abs(intx[0]) >= 9007199254740992.0:
        return 0
    sign = -1 if _fmod(intx[0], 2.0) != 0.0 else 1
    if abs(fracx) == 0.5:
        if fracx < 0.0:
            sign = -sign
        result.val = -1.0 if sign != 1 else 1.0
        return 0
    if abs(fracx) > 0.5:
        sign = -sign
        fracx = fracx - 1.0 if fracx > 0.0 else fracx + 1.0
    status = 0
    if fracx > 0.25:
        status = cos_pi_taylor(fracx - 0.5, result)
    elif fracx < -0.25:
        status = cos_pi_taylor(fracx + 0.5, result)
        sign = -sign
    else:
        status = sin_pi_taylor(fracx, result)
    if sign != 1:
        result.val = -result.val
    return status

def gsl_sf_cos_pi_e(x, result):
    intx = [0.0]
    fracx = 0.0
    sign = 1
    if not gsl_finite(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    result.val = 0.0
    result.err = 0.0
    fracx = _modf(x, (intx, 0))
    if abs(fracx) == 0.5:
        return 0
    if abs(intx[0]) >= 9007199254740992.0:
        result.val = 1.0
        return 0
    sign = -1 if _fmod(intx[0], 2.0) != 0.0 else 1
    if fracx == 0.0:
        result.val = -1.0 if sign != 1 else 1.0
        return 0
    if abs(fracx) > 0.5:
        sign = -sign
        fracx = fracx - 1.0 if fracx > 0.0 else fracx + 1.0
    status = 0
    if fracx > 0.25:
        status = sin_pi_taylor(fracx - 0.5, result)
        sign = -sign
    elif fracx < -0.25:
        status = sin_pi_taylor(fracx + 0.5, result)
    else:
        status = cos_pi_taylor(fracx, result)
    if sign != 1:
        result.val = -result.val
    return status

def gsl_sf_sin_pi(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_sin_pi_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_sin_pi_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_cos_pi(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_cos_pi_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_cos_pi_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..sys.infnan import gsl_finite
