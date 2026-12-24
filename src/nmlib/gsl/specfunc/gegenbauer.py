"""Translated from specfunc/gegenbauer.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _acos, _cos, _fdiv, _nan
from .._types import gsl_sf_result_struct

def gsl_sf_gegenpoly_1_e(lambda_, x, result):
    if lambda_ == 0.0:
        result.val = 2.0 * x
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 2.0 * lambda_ * x
        result.err = 8.881784197001252e-16 * abs(result.val)
        return 0

def gsl_sf_gegenpoly_2_e(lambda_, x, result):
    if lambda_ == 0.0:
        txx = 2.0 * x * x
        result.val = -1.0 + txx
        result.err = 4.440892098500626e-16 * abs(txx)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = lambda_ * (-1.0 + 2.0 * (1.0 + lambda_) * x * x)
        result.err = 2.220446049250313e-16 * (2.0 * abs(result.val) + abs(lambda_))
        return 0

def gsl_sf_gegenpoly_3_e(lambda_, x, result):
    if lambda_ == 0.0:
        result.val = x * (-2.0 + 1.3333333333333333 * x * x)
        result.err = 2.220446049250313e-16 * (2.0 * abs(result.val) + abs(x))
        return 0
    else:
        c = 4.0 + lambda_ * (6.0 + 2.0 * lambda_)
        result.val = 2.0 * lambda_ * x * (-1.0 - lambda_ + c * x * x / 3.0)
        result.err = 2.220446049250313e-16 * (2.0 * abs(result.val) + abs(lambda_ * x))
        return 0

def gsl_sf_gegenpoly_n_e(n, lambda_, x, result):
    if lambda_ <= -0.5 or n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n == 1:
        return gsl_sf_gegenpoly_1_e(lambda_, x, result)
    elif n == 2:
        return gsl_sf_gegenpoly_2_e(lambda_, x, result)
    elif n == 3:
        return gsl_sf_gegenpoly_3_e(lambda_, x, result)
    elif lambda_ == 0.0 and (x >= -1.0 and x <= 1.0):
        z = n * _acos(x)
        result.val = 2.0 * _cos(z) / n if n else _fdiv(2.0 * _cos(z), n)
        result.err = 4.440892098500626e-16 * abs(z * result.val)
        return 0
    else:
        g2 = gsl_sf_result_struct()
        g3 = gsl_sf_result_struct()
        stat_g2 = gsl_sf_gegenpoly_2_e(lambda_, x, g2)
        stat_g3 = gsl_sf_gegenpoly_3_e(lambda_, x, g3)
        stat_g = stat_g2 if stat_g2 != 0 else stat_g3 if stat_g3 != 0 else 0
        gkm2 = g2.val
        gkm1 = g3.val
        gk = 0.0
        for k in range(4, n + 1):
            gk = (2.0 * (k + lambda_ - 1.0) * x * gkm1 - (k + 2.0 * lambda_ - 2.0) * gkm2) / k if k else _fdiv(2.0 * (k + lambda_ - 1.0) * x * gkm1 - (k + 2.0 * lambda_ - 2.0) * gkm2, k)
            gkm2 = gkm1
            gkm1 = gk
        result.val = gk
        result.err = 2.220446049250313e-16 * n * abs(gk)
        return stat_g

def gsl_sf_gegenpoly_array(nmax, lambda_, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if lambda_ <= -0.5 or nmax < 0:
        gsl_error('domain error', 1)
        return 1
    result_array_b[result_array_o] = 1.0
    if nmax == 0:
        return 0
    if lambda_ == 0.0:
        result_array_b[result_array_o + 1] = 2.0 * x
    else:
        result_array_b[result_array_o + 1] = 2.0 * lambda_ * x
    for k in range(2, nmax + 1):
        term1 = 2.0 * (k + lambda_ - 1.0) * x * result_array_b[result_array_o + (k - 1)]
        term2 = (k + 2.0 * lambda_ - 2.0) * result_array_b[result_array_o + (k - 2)]
        result_array_b[result_array_o + k] = (term1 - term2) / k if k else _fdiv(term1 - term2, k)
    return 0

def gsl_sf_gegenpoly_1(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gegenpoly_1_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_gegenpoly_1_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gegenpoly_2(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gegenpoly_2_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_gegenpoly_2_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gegenpoly_3(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gegenpoly_3_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_gegenpoly_3_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gegenpoly_n(n, lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gegenpoly_n_e(n, lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_gegenpoly_n_e(n, lambda, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
