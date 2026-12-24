"""Translated from specfunc/bessel_I0.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _sqrt
from .._types import gsl_sf_result_struct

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
bi0_data = [-0.07660547252839145, 1.9273379539938083, 0.22826445869203013, 0.013048914667072904, 0.0004344270900816487, 9.42265768600193e-06, 1.4340062895106e-07, 1.61384906966e-09, 1.396650044e-11, 9.579451e-14, 5.3339e-16, 2.45e-18]
bi0_cs = cheb_series_struct((bi0_data, 0), 11, -1.0, 1.0, 11)
ai0_data = [0.07575994494023797, 0.00759138081082334, 0.00041531313389237, 1.070076463439e-05, -7.90117997921e-06, -7.8261435014e-07, 2.7838499429e-07, 8.2524726e-09, -1.204463945e-08, 1.55964859e-09, 2.2925563e-10, -1.1916228e-10, 1.757854e-11, 1.12822e-12, -1.14684e-12, 2.7155e-13, -2.415e-14, -6.08e-15, 3.14e-15, -7.1e-16, 7e-17]
ai0_cs = cheb_series_struct((ai0_data, 0), 20, -1.0, 1.0, 13)
ai02_data = [0.05449041101410882, 0.00336911647825569, 6.889758346918e-05, 2.89137052082e-06, 2.0489185893e-07, 2.266668991e-08, 3.39623203e-09, 4.9406022e-10, 1.188914e-11, -3.149915e-11, -1.32158e-11, -1.79419e-12, 7.1801e-13, 3.8529e-13, 1.539e-14, -4.151e-14, -9.54e-15, 3.82e-15, 1.76e-15, -3.4e-16, -2.7e-16, 3e-17]
ai02_cs = cheb_series_struct((ai02_data, 0), 21, -1.0, 1.0, 11)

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

def gsl_sf_bessel_I0_scaled_e(x, result):
    y = abs(x)
    if y < 2.9802322387695312e-08:
        result.val = 1.0 - y
        result.err = 0.5 * y * y
        return 0
    elif y <= 3.0:
        ey = _exp(-y)
        c = gsl_sf_result_struct()
        cheb_eval_e(bi0_cs, y * y / 4.5 - 1.0, c)
        result.val = ey * (2.75 + c.val)
        result.err = 2.220446049250313e-16 * abs(result.val) + ey * c.err
        return 0
    elif y <= 8.0:
        sy = _sqrt(y)
        c = gsl_sf_result_struct()
        cheb_eval_e(ai0_cs, ((48.0 / y if y else _fdiv(48.0, y)) - 11.0) / 5.0, c)
        result.val = (0.375 + c.val) / sy if sy else _fdiv(0.375 + c.val, sy)
        result.err = 4.440892098500626e-16 * (0.375 + abs(c.val)) / sy if sy else _fdiv(4.440892098500626e-16 * (0.375 + abs(c.val)), sy)
        result.err += c.err / sy if sy else _fdiv(c.err, sy)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        sy = _sqrt(y)
        c = gsl_sf_result_struct()
        cheb_eval_e(ai02_cs, (16.0 / y if y else _fdiv(16.0, y)) - 1.0, c)
        result.val = (0.375 + c.val) / sy if sy else _fdiv(0.375 + c.val, sy)
        result.err = 4.440892098500626e-16 * (0.375 + abs(c.val)) / sy if sy else _fdiv(4.440892098500626e-16 * (0.375 + abs(c.val)), sy)
        result.err += c.err / sy if sy else _fdiv(c.err, sy)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_I0_e(x, result):
    y = abs(x)
    if y < 2.9802322387695312e-08:
        result.val = 1.0
        result.err = 0.5 * y * y
        return 0
    elif y <= 3.0:
        c = gsl_sf_result_struct()
        cheb_eval_e(bi0_cs, y * y / 4.5 - 1.0, c)
        result.val = 2.75 + c.val
        result.err = 2.220446049250313e-16 * (2.75 + abs(c.val))
        result.err += c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif y < 708.782712893384:
        ey = _exp(y)
        b_scaled = gsl_sf_result_struct()
        gsl_sf_bessel_I0_scaled_e(x, b_scaled)
        result.val = ey * b_scaled.val
        result.err = ey * b_scaled.err + y * 2.220446049250313e-16 * abs(result.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_bessel_I0_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_I0_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_I0_scaled_e(x, &result);', status)
        return result.val
    return result.val

def gsl_sf_bessel_I0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_I0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_I0_e(x, &result);', status)
        return result.val
    return result.val
from .._err import gsl_error
