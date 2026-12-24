"""Translated from specfunc/log/log1pmx.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Struct, _fdiv, _inf, _log, _nan
from ..._types import gsl_sf_result_struct

class cheb_series_struct(_Struct):
    __slots__ = ('c', 'order', 'a', 'b', 'order_sp')

    def __init__(self, c=None, order=0, a=0.0, b=0.0, order_sp=0):
        self.c = c
        self.order = order
        self.a = a
        self.b = b
        self.order_sp = order_sp

    def copy(self):
        return cheb_series_struct(self.c, self.order, self.a, self.b, self.order_sp)
_kernel_cheb_lopxmx_data = [-1.121002313237441, 0.19553462773379388, -0.01467470453808084, 0.0016667825047436548, -0.0001854335614770037, 2.280154021771635e-05, -2.803125311663352e-06, 3.593656887252216e-07, -4.624185704106206e-08, 6.082263745940399e-09, -8.033982442481579e-10, 1.0751718277499374e-10, -1.4445310914224613e-11, 1.9573912180610338e-12, -2.6614436796793063e-13, 3.6402634315269587e-14, -4.9937495922755005e-15, 6.880289021884681e-16, -9.503412979480427e-17, 1.3170135013050997e-17]
_kernel_log1pmx_p = [0.6666666666666669, 0.3999999999997768, 0.2857142857784595, 0.2222222142048249, 0.18181870670924566, 0.15382646727504887, 0.1337701340211177, 0.11201972567415432, 0.143418239946679]
_kernel_poly_c = [-2.235651930597462e-19, 2.940586343578596e-18, -3.789960109881768e-17, 5.033866177450629e-16, -6.727499940617618e-15, 9.05154501709176e-14, -1.227991342100528e-12, 1.682802950594021e-11, -2.3348891025953613e-10, 3.2910817827043572e-09, -4.735501009531037e-08, 7.008541494105939e-07, -1.0804834803413368e-05, 0.00017767950565613093, -0.003287070854638422, -0.06891891891891892, -0.23481436090976654]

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

def gsl_sf_log1pmx_e(x, result):
    if x < -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == -1.0:
        result.val = -_inf
        result.err = 0.0
        return 0
    elif -0.425 < x and x < 0.7:
        return kernel_log1pmx(x, result)
    elif -0.5 <= x and x <= -0.425:
        return kernel_cheb(x, result)
    elif x < -0.5:
        return kernel_logmxp1(1.0 + x, result)
    elif x <= 1.0:
        return kernel_poly(x, result)
    else:
        lterm = gsl_sf_log1p(x)
        result.val = lterm - x
        result.err = 4.440892098500626e-16 * (abs(lterm) + abs(x))
        return 0

def gsl_sf_log1pmx(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_log1pmx_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_log1pmx_e(x, &result)', status)
        return result.val
    return result.val

def kernel_cheb(x, result):
    lopxmx_cs = cheb_series_struct((_kernel_cheb_lopxmx_data, 0), 19, -1.0, 1.0, 9)
    t = _fdiv(0.5 * (8.0 * x + 1.0), x + 2.0)
    x2 = x * x
    r = gsl_sf_result_struct()
    cheb_eval_e(lopxmx_cs, t, r)
    result.val = x2 * r.val
    result.err = x2 * r.err + 4.440892098500626e-16 * abs(result.val)
    return 0

def kernel_log1pmx(x, result):
    r = _fdiv(x, x + 2.0)
    t = r * r
    hxsq = x * x / 2.0
    w = _kernel_log1pmx_p[0] + t * (_kernel_log1pmx_p[1] + t * (_kernel_log1pmx_p[2] + t * (_kernel_log1pmx_p[3] + t * (_kernel_log1pmx_p[4] + t * (_kernel_log1pmx_p[5] + t * (_kernel_log1pmx_p[6] + t * (_kernel_log1pmx_p[7] + t * _kernel_log1pmx_p[8])))))))
    result.val = r * (w * t + hxsq) - hxsq
    result.err = 8.881784197001252e-16 * abs(result.val)
    return 0

def kernel_logmxp1(x, result):
    r = gsl_sf_result_struct()
    if x <= 0.3:
        lterm = _log(x)
        result.val = lterm + 1.0 - x
        result.err = 4.440892098500626e-16 * (abs(lterm) + 1.0 + abs(x))
    elif x <= 0.4:
        u = (x - 0.375) / 0.375
        status = kernel_log1pmx(u, r)
        if status:
            return status
        result.val = r.val - 0.35582925301172624 + 0.625 * u
        result.err = r.err + 4.440892098500626e-16 * (abs(r.val) + 0.35582925301172624 + abs(0.625 * u))
    else:
        u = 2.0 * (x - 0.5)
        status = kernel_log1pmx(u, r)
        if status:
            return status
        result.val = r.val - 0.19314718055994531 + 0.5 * u
        result.err = r.err + 4.440892098500626e-16 * (abs(r.val) + 0.19314718055994531 + abs(0.5 * u))
    return 0

def kernel_poly(x, result):
    z = (x - 0.85) / 0.15
    p = _kernel_poly_c[0]
    for i in range(1, 17):
        p = p * z + _kernel_poly_c[i]
    result.val = p
    result.err = 6.661338147750939e-16 * abs(result.val)
    return 0
from ..._err import gsl_error
from ...specfunc.log_.log1p import gsl_sf_log1p
