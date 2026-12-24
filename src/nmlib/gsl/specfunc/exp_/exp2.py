"""Translated from specfunc/exp/exp2.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _exp2, _inf
from ..._types import gsl_sf_result_struct

def gsl_sf_exp2_e(x, result):
    if x >= 1024.0:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x <= -1075.0:
        result.val = 0.0
        result.err = 5e-324
        return 0
    else:
        result.val = _exp2(x)
        if abs(result.val) < 2.2250738585072014e-308:
            result.err = 5e-324
        else:
            result.err = 6.661338147750939e-16 * abs(result.val)
        return 0

def gsl_sf_exp2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_exp2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_exp2_e(x, &result)', status)
        return result.val
    return result.val
from ..._err import gsl_error
