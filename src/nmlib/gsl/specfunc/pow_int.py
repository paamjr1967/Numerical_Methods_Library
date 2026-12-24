"""Translated from specfunc/pow_int.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf
from .._types import gsl_sf_result_struct

def gsl_sf_pow_int_e(x, n, result):
    value = 1.0
    count = 0
    if n < 0:
        un = -(n & 4294967295) & 4294967295
        if x == 0.0:
            u = 1.0 / x if x else _fdiv(1.0, x)
            result.val = u if un % 2 else u * u
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        x = 1.0 / x if x else _fdiv(1.0, x)
    else:
        un = n & 4294967295
    while True:
        if un & 1:
            value *= x
        un = un >> 1
        x *= x
        count += 1
        if not un:
            break
    result.val = value
    result.err = 4.440892098500626e-16 * (count + 1.0) * abs(value)
    return 0

def gsl_sf_pow_int(x, n):
    result = gsl_sf_result_struct()
    status = gsl_sf_pow_int_e(x, n, result)
    if status != 0:
        gsl_error('gsl_sf_pow_int_e(x, n, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
