"""Translated from specfunc/trig/sinc.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _fdiv, _floor, _fmod
from ..._types import gsl_sf_result_struct
_sinc_small_P = [-1.6449340668482264, 0.8117424252833519, -0.19075182412194128, 0.026147847813078808, -0.0023460809634923995, 0.00014842817816693618, -6.972960555564221e-06, 2.459180384815939e-07]
_h_small_P = [-1.6449340668482264, 0.8117424252833519, -0.19075182412194153, 0.026147847813084678, -0.0023460809635595064, 0.000148428178560609, -6.972961700747293e-06, 2.45919347216875e-07]

def gsl_sf_sinc_e(x, result):
    a = abs(x)
    s = gsl_sf_result_struct()
    r = [0.0]
    sign = [0]
    if a <= 0.5:
        return sinc_small(x, result)
    if a >= 4503599627370496.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    reduce_nearest(a, (r, 0), (sign, 0))
    if r[0] == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    status = h_small(r[0], s)
    if status:
        return status
    y = s.val / a if a else _fdiv(s.val, a)
    result.val = -y if sign[0] < 0 else y
    result.err = (s.err / a if a else _fdiv(s.err, a)) + 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_sinc(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_sinc_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_sinc_e(x, &result)', status)
        return result.val
    return result.val

def sinc_small(x, result):
    z = x * x
    p = _sinc_small_P[0] + z * (_sinc_small_P[1] + z * (_sinc_small_P[2] + z * (_sinc_small_P[3] + z * (_sinc_small_P[4] + z * (_sinc_small_P[5] + z * (_sinc_small_P[6] + z * _sinc_small_P[7]))))))
    result.val = 1.0 + z * p
    result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def h_small(r, result):
    z = r * r
    p = _h_small_P[0] + z * (_h_small_P[1] + z * (_h_small_P[2] + z * (_h_small_P[3] + z * (_h_small_P[4] + z * (_h_small_P[5] + z * (_h_small_P[6] + z * _h_small_P[7]))))))
    result.val = r + r * z * p
    result.err = 6.661338147750939e-16 * abs(result.val)
    return 0

def reduce_nearest(a, r, sign):
    n = _floor(a)
    f = a - n
    if f > 0.5:
        n += 1.0
        f -= 1.0
    r[0][r[1]] = f
    sign[0][sign[1]] = -1 if _fmod(n, 2.0) != 0.0 else 1
from ..._err import gsl_error
