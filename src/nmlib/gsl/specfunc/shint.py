"""Translated from specfunc/shint.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _inf, _nan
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
shi_data = [0.007837268568890094, 0.003922766493423456, 4.134678788761727e-06, 2.4707480372883e-09, 9.379295591e-13, 2.451817e-16, 4.67e-20]
shi_cs = cheb_series_struct((shi_data, 0), 6, -1.0, 1.0, 6)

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

def gsl_sf_Shi_e(x, result):
    xsml = 1.4901161193847656e-08
    ax = abs(x)
    if ax < xsml:
        result.val = x
        result.err = 0.0
        return 0
    elif ax <= 0.375:
        result_c = gsl_sf_result_struct()
        cheb_eval_e(shi_cs, 128.0 * x * x / 9.0 - 1.0, result_c)
        result.val = x * (1.0 + result_c.val)
        result.err = x * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result_Ei = gsl_sf_result_struct()
        result_E1 = gsl_sf_result_struct()
        status_Ei = gsl_sf_expint_Ei_e(x, result_Ei)
        status_E1 = gsl_sf_expint_E1_e(x, result_E1)
        result.val = 0.5 * (result_Ei.val + result_E1.val)
        result.err = 0.5 * (result_Ei.err + result_E1.err)
        result.err += 4.440892098500626e-16 * abs(result.val)
        if status_Ei == 15 and status_E1 == 15:
            gsl_error('underflow', 15)
            return 15
        elif status_Ei == 16 or status_E1 == 16:
            gsl_error('overflow', 16)
            return 16
        else:
            return 0

def gsl_sf_Chi_e(x, result):
    result_Ei = gsl_sf_result_struct()
    result_E1 = gsl_sf_result_struct()
    status_Ei = gsl_sf_expint_Ei_e(x, result_Ei)
    status_E1 = gsl_sf_expint_E1_e(x, result_E1)
    if status_Ei == 1 or status_E1 == 1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif status_Ei == 15 and status_E1 == 15:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif status_Ei == 16 or status_E1 == 16:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        result.val = 0.5 * (result_Ei.val - result_E1.val)
        result.err = 0.5 * (result_Ei.err + result_E1.err)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_Shi(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_Shi_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_Shi_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_Chi(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_Chi_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_Chi_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.expint import gsl_sf_expint_E1_e, gsl_sf_expint_Ei_e
