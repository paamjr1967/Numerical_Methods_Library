"""Translated from specfunc/log.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _atan2, _fdiv, _log, _nan
from .._types import gsl_sf_result_struct

def cheb_eval_e(cs, x, result):
    d = 0.0
    dd = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    e = 0.0
    for j in range(cs.order, 1 - 1, -1):
        temp = d
        d = y2 * d - dd + cs.c[0][cs.c[1] + j]
        e += abs(y2 * temp) + abs(dd) + abs(cs.c[0][cs.c[1] + j])
        dd = temp
    temp = d
    d = y * d - dd + 0.5 * cs.c[0][cs.c[1]]
    e += abs(y * temp) + abs(dd) + 0.5 * abs(cs.c[0][cs.c[1]])
    result.val = d
    result.err = 2.220446049250313e-16 * e + abs(cs.c[0][cs.c[1] + cs.order])
    return 0

def gsl_sf_log_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        result.val = _log(x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_log_abs_e(x, result):
    if x == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        result.val = _log(abs(x))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_complex_log_e(zr, zi, lnr, theta):
    if zr != 0.0 or zi != 0.0:
        ax = abs(zr)
        ay = abs(zi)
        min_ = ax if ax < ay else ay
        max_ = ax if ax > ay else ay
        lnr.val = _log(max_) + 0.5 * _log(1.0 + (min_ / max_ if max_ else _fdiv(min_, max_)) * (min_ / max_ if max_ else _fdiv(min_, max_)))
        lnr.err = 4.440892098500626e-16 * abs(lnr.val)
        theta.val = _atan2(zi, zr)
        theta.err = 2.220446049250313e-16 * abs(lnr.val)
        return 0
    else:
        lnr.val = _nan
        lnr.err = _nan
        theta.val = _nan
        theta.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_log_1plusx_e(x, result):
    return gsl_sf_log1p_e(x, result)

def gsl_sf_log_1plusx_mx_e(x, result):
    return gsl_sf_log1pmx_e(x, result)

def gsl_sf_log(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_log_abs(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log_abs_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log_abs_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_log_1plusx(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log_1plusx_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log_1plusx_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_log_1plusx_mx(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log_1plusx_mx_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log_1plusx_mx_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.log_.log1p import gsl_sf_log1p_e
from ..specfunc.log_.log1pmx import gsl_sf_log1pmx_e
