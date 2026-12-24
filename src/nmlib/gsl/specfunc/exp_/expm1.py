"""Translated from specfunc/exp/expm1.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _expm1, _inf
from ..._types import gsl_sf_result_struct

def gsl_sf_expm1_e(x, result):
    if x > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        result.val = _expm1(x)
        result.err = 6.661338147750939e-16 * abs(result.val)
        return 0

def gsl_sf_expm1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expm1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expm1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_expm1(x):
    result = gsl_sf_result_struct()
    if x > 709.782712893384:
        return _inf
    gsl_sf_expm1_e(x, result)
    return result.val
from ..._err import gsl_error
