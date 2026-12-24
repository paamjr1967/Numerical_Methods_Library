"""Translated from specfunc/log/log1p.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _inf, _log1p, _nan
from ..._types import gsl_sf_result_struct

def gsl_sf_log1p_e(x, result):
    if x < -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == -1.0:
        result.val = -_inf
        result.err = 0.0
        return 0
    elif x > 1.7976931348623157e+308:
        result.val = x
        result.err = 0.0
        return 0
    else:
        result.val = _log1p(x)
        result.err = 6.661338147750939e-16 * abs(result.val)
        return 0

def gsl_sf_log1p(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log1p_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log1p_e(x, &result)', status)
        return result.val
    return result.val
from ..._err import gsl_error
