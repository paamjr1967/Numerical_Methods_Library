"""Translated from specfunc/erf/erfc.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _erfc, _fdiv, _inf, _log
from ..._types import gsl_sf_result_struct

def gsl_sf_erfc_e(x, result):
    result.val = _erfc(x)
    if abs(result.val) < 2.2250738585072014e-308:
        result.err = 5e-324
    else:
        result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_log_erfc_e(x, result):
    ax = abs(x)
    r = gsl_sf_result_struct()
    s = gsl_sf_result_struct()
    if x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    if ax < 0.5:
        status = gsl_sf_erf_e(x, r)
        if status:
            return status
        status = gsl_sf_log1p_e(-r.val, s)
        if status:
            return status
        result.val = s.val
        result.err = s.err + _fdiv(r.err, abs(1.0 - r.val))
        if result.err == 0.0 and result.val != 0.0:
            result.err = 5e-324
        return 0
    if x < 0.0:
        axv = -x
        if axv >= 6.0:
            result.val = 0.6931471805599453
            result.err = 2.220446049250313e-16 * abs(result.val)
            return 0
        status = gsl_sf_erfc_e(axv, r)
        if status:
            return status
        status = gsl_sf_log1p_e(-0.5 * r.val, s)
        if status:
            return status
        result.val = 0.6931471805599453 + s.val
        result.err = s.err + _fdiv(r.err, abs(2.0 - r.val)) + 2.220446049250313e-16 * abs(result.val)
        return 0
    if x <= 5.0:
        status = gsl_sf_erfc_e(x, r)
        if status:
            return status
        result.val = _log(r.val)
        result.err = _fdiv(r.err, abs(r.val)) + 2.220446049250313e-16 * abs(result.val)
        return 0
    if x >= 1.3407807929942597e+154:
        result.val = -_inf
        result.err = 0.0
        return 0
    status = gsl_sf_erfcx_e(x, r)
    if status:
        return status
    logr = _log(r.val)
    x2 = x * x
    result.val = logr - x2
    result.err = _fdiv(r.err, abs(r.val)) + 2.220446049250313e-16 * abs(logr) + 2.220446049250313e-16 * x2 + 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_erfc(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_erfc_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_erfc_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_log_erfc(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log_erfc_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log_erfc_e(x, &result)', status)
        return result.val
    return result.val
from ..._err import gsl_error
from ...specfunc.erf_.erf import gsl_sf_erf_e
from ...specfunc.erf_.erfcx import gsl_sf_erfcx_e
from ...specfunc.log_.log1p import gsl_sf_log1p_e
