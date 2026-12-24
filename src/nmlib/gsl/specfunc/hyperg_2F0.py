"""Translated from specfunc/hyperg_2F0.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _nan, _pow
from .._types import gsl_sf_result_struct

def gsl_sf_hyperg_2F0_e(a, b, x, result):
    if x < 0.0:
        U = gsl_sf_result_struct()
        pre = _pow(-1.0 / x if x else _fdiv(-1.0, x), a)
        stat_U = gsl_sf_hyperg_U_e(a, 1.0 + a - b, -1.0 / x if x else _fdiv(-1.0, x), U)
        result.val = pre * U.val
        result.err = 2.220446049250313e-16 * abs(result.val) + pre * U.err
        return stat_U
    elif x == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_hyperg_2F0(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_2F0_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_2F0_e(a, b, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.hyperg_U import gsl_sf_hyperg_U_e
