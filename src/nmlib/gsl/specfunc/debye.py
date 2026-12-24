"""Translated from specfunc/debye.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _floor, _int, _nan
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
adeb1_data = [2.400659719038141, 0.19372130421893602, -0.006232912455489577, 0.000351117477020648, -2.28222466701231e-05, 1.580546787503e-06, -1.135378197072e-07, 8.3583361188e-09, -6.264424787e-10, 4.76033489e-11, -3.6574154e-12, 2.835431e-13, -2.21473e-14, 1.7409e-15, -1.376e-16, 1.09e-17, -9e-19]
adeb1_cs = cheb_series_struct((adeb1_data, 0), 16, -1.0, 1.0, 9)
adeb2_data = [2.594381023257077, 0.286335720453072, -0.010206265615804672, 0.0006049109775346844, -4.0525765895021e-05, 2.8633826328811e-06, -2.086394303065e-07, 1.55237875826e-08, -1.1731280087e-09, 8.97358589e-11, -6.9317614e-12, 5.398057e-13, -4.23241e-14, 3.3378e-15, -2.645e-16, 2.11e-17, -1.7e-18, 1e-19]
adeb2_cs = cheb_series_struct((adeb2_data, 0), 17, -1.0, 1.0, 10)
adeb3_data = [2.707737068327441, 0.34006813521109175, -0.01294515018444087, 0.0007963755380173816, -5.46360009590824e-05, 3.9243019598805e-06, -2.894032823539e-07, 2.17317613962e-08, -1.654209995e-09, 1.272796189e-10, -9.8796346e-12, 7.725074e-13, -6.07797e-14, 4.8076e-15, -3.82e-16, 3.05e-17, -2.4e-18]
adeb3_cs = cheb_series_struct((adeb3_data, 0), 16, -1.0, 1.0, 10)
adeb4_data = [2.7818694150205237, 0.37497678352689284, -0.014940907399031584, 0.000945679811437042, -6.6132916138933e-05, 4.815632982144e-06, -3.588083958759e-07, 2.71601187416e-08, -2.0807099122e-09, 1.609383869e-10, -1.25470979e-11, 9.847265e-13, -7.77237e-14, 6.1648e-15, -4.911e-16, 3.93e-17, -3.2e-18]
adeb4_cs = cheb_series_struct((adeb4_data, 0), 16, -1.0, 1.0, 10)
adeb5_data = [2.834026954683453, 0.39940988571062663, -0.016456676477309966, 0.001065213834066454, -7.56730374875418e-05, 5.5745985240273e-06, -4.190692330918e-07, 3.19456143678e-08, -2.4613318171e-09, 1.912801633e-10, -1.49720049e-11, 1.1790312e-12, -9.33329e-14, 7.4218e-15, -5.925e-16, 4.75e-17, -3.9e-18]
adeb5_cs = cheb_series_struct((adeb5_data, 0), 16, -1.0, 1.0, 10)
adeb6_data = [2.8726727134130123, 0.41743753523390276, -0.017645384935406787, 0.0011629852733494555, -8.37118027357117e-05, 6.2283611596189e-06, -4.718644465636e-07, 3.61950397806e-08, -2.803036801e-09, 2.187681983e-10, -1.71857387e-11, 1.3575809e-12, -1.07758e-13, 8.5893e-15, -6.872e-16, 5.52e-17, -4.4e-18]
adeb6_cs = cheb_series_struct((adeb6_data, 0), 16, -1.0, 1.0, 10)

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

def gsl_sf_debye_1_e(x, result):
    val_infinity = 1.6449340668482264
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 2.9802322387695312e-08:
        result.val = 1.0 - 0.25 * x + x * x / 36.0
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb1_cs, t, c)
        result.val = c.val - 0.25 * x
        result.err = c.err + 0.25 * x * 2.220446049250313e-16
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        sum = 0.0
        xk = nexp * x
        rk = float(nexp)
        for i in range(nexp, 1 - 1, -1):
            sum *= ex
            sum += (1.0 + (1.0 / xk if xk else _fdiv(1.0, xk))) / rk if rk else _fdiv(1.0 + (1.0 / xk if xk else _fdiv(1.0, xk)), rk)
            rk -= 1.0
            xk -= x
        result.val = (val_infinity / x if x else _fdiv(val_infinity, x)) - sum * ex
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < xcut:
        result.val = (val_infinity - _exp(-x) * (x + 1.0)) / x if x else _fdiv(val_infinity - _exp(-x) * (x + 1.0), x)
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        result.val = val_infinity / x if x else _fdiv(val_infinity, x)
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_debye_2_e(x, result):
    val_infinity = 4.808227612638377
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        result.val = 1.0 - x / 3.0 + x * x / 24.0
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb2_cs, t, c)
        result.val = c.val - x / 3.0
        result.err = c.err + 2.220446049250313e-16 * x / 3.0
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        xk = nexp * x
        rk = float(nexp)
        sum = 0.0
        for i in range(nexp, 1 - 1, -1):
            sum *= ex
            sum += (1.0 + (2.0 / xk if xk else _fdiv(2.0, xk)) + _fdiv(2.0, xk * xk)) / rk if rk else _fdiv(1.0 + (2.0 / xk if xk else _fdiv(2.0, xk)) + _fdiv(2.0, xk * xk), rk)
            rk -= 1.0
            xk -= x
        result.val = _fdiv(val_infinity, x * x) - 2.0 * sum * ex
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < xcut:
        x2 = x * x
        sum = 2.0 + 2.0 * x + x2
        result.val = (val_infinity - 2.0 * sum * _exp(-x)) / x2 if x2 else _fdiv(val_infinity - 2.0 * sum * _exp(-x), x2)
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        result.val = (val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)
        result.err = 2.220446049250313e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_debye_3_e(x, result):
    val_infinity = 19.481818206800487
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        result.val = 1.0 - 3.0 * x / 8.0 + x * x / 20.0
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb3_cs, t, c)
        result.val = c.val - 0.375 * x
        result.err = c.err + 8.326672684688674e-17 * x
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        xk = nexp * x
        rk = float(nexp)
        sum = 0.0
        for i in range(nexp, 1 - 1, -1):
            xk_inv = 1.0 / xk if xk else _fdiv(1.0, xk)
            sum *= ex
            sum += (((6.0 * xk_inv + 6.0) * xk_inv + 3.0) * xk_inv + 1.0) / rk if rk else _fdiv(((6.0 * xk_inv + 6.0) * xk_inv + 3.0) * xk_inv + 1.0, rk)
            rk -= 1.0
            xk -= x
        result.val = _fdiv(val_infinity, x * x * x) - 3.0 * sum * ex
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x < xcut:
        x3 = x * x * x
        sum = 6.0 + 6.0 * x + 3.0 * x * x + x3
        result.val = (val_infinity - 3.0 * sum * _exp(-x)) / x3 if x3 else _fdiv(val_infinity - 3.0 * sum * _exp(-x), x3)
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        result.val = ((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)
        result.err = 2.220446049250313e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_debye_4_e(x, result):
    val_infinity = 99.54506449376352
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        result.val = 1.0 - 2.0 * x / 5.0 + x * x / 18.0
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb4_cs, t, c)
        result.val = c.val - 2.0 * x / 5.0
        result.err = c.err + 4.440892098500626e-16 * x / 5.0
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        xk = nexp * x
        rk = float(nexp)
        sum = 0.0
        for i in range(nexp, 1 - 1, -1):
            xk_inv = 1.0 / xk if xk else _fdiv(1.0, xk)
            sum *= ex
            sum += ((((24.0 * xk_inv + 24.0) * xk_inv + 12.0) * xk_inv + 4.0) * xk_inv + 1.0) / rk if rk else _fdiv((((24.0 * xk_inv + 24.0) * xk_inv + 12.0) * xk_inv + 4.0) * xk_inv + 1.0, rk)
            rk -= 1.0
            xk -= x
        result.val = _fdiv(val_infinity, x * x * x * x) - 4.0 * sum * ex
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x < xcut:
        x2 = x * x
        x4 = x2 * x2
        sum = 24.0 + 24.0 * x + 12.0 * x2 + 4.0 * x2 * x + x4
        result.val = (val_infinity - 4.0 * sum * _exp(-x)) / x4 if x4 else _fdiv(val_infinity - 4.0 * sum * _exp(-x), x4)
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        result.val = (((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x)
        result.err = 2.220446049250313e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_debye_5_e(x, result):
    val_infinity = 610.4058371906694
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        result.val = 1.0 - 5.0 * x / 12.0 + 5.0 * x * x / 84.0
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb5_cs, t, c)
        result.val = c.val - 5.0 * x / 12.0
        result.err = c.err + 1.1102230246251565e-15 * x / 12.0
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        xk = nexp * x
        rk = float(nexp)
        sum = 0.0
        for i in range(nexp, 1 - 1, -1):
            xk_inv = 1.0 / xk if xk else _fdiv(1.0, xk)
            sum *= ex
            sum += (((((120.0 * xk_inv + 120.0) * xk_inv + 60.0) * xk_inv + 20.0) * xk_inv + 5.0) * xk_inv + 1.0) / rk if rk else _fdiv(((((120.0 * xk_inv + 120.0) * xk_inv + 60.0) * xk_inv + 20.0) * xk_inv + 5.0) * xk_inv + 1.0, rk)
            rk -= 1.0
            xk -= x
        result.val = _fdiv(val_infinity, x * x * x * x * x) - 5.0 * sum * ex
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x < xcut:
        x2 = x * x
        x4 = x2 * x2
        x5 = x4 * x
        sum = 120.0 + 120.0 * x + 60.0 * x2 + 20.0 * x2 * x + 5.0 * x4 + x5
        result.val = (val_infinity - 5.0 * sum * _exp(-x)) / x5 if x5 else _fdiv(val_infinity - 5.0 * sum * _exp(-x), x5)
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        result.val = ((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x)) / x if x else _fdiv((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x), x)
        result.err = 2.220446049250313e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_debye_6_e(x, result):
    val_infinity = 4356.068878289907
    xcut = 708.3964185322641
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        result.val = 1.0 - 3.0 * x / 7.0 + x * x / 16.0
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(adeb6_cs, t, c)
        result.val = c.val - 3.0 * x / 7.0
        result.err = c.err + 6.661338147750939e-16 * x / 7.0
        return 0
    elif x < 35.350506208557206:
        nexp = _int(_floor(xcut / x if x else _fdiv(xcut, x)))
        ex = _exp(-x)
        xk = nexp * x
        rk = float(nexp)
        sum = 0.0
        for i in range(nexp, 1 - 1, -1):
            xk_inv = 1.0 / xk if xk else _fdiv(1.0, xk)
            sum *= ex
            sum += ((((((720.0 * xk_inv + 720.0) * xk_inv + 360.0) * xk_inv + 120.0) * xk_inv + 30.0) * xk_inv + 6.0) * xk_inv + 1.0) / rk if rk else _fdiv((((((720.0 * xk_inv + 720.0) * xk_inv + 360.0) * xk_inv + 120.0) * xk_inv + 30.0) * xk_inv + 6.0) * xk_inv + 1.0, rk)
            rk -= 1.0
            xk -= x
        result.val = _fdiv(val_infinity, x * x * x * x * x * x) - 6.0 * sum * ex
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x < xcut:
        x2 = x * x
        x4 = x2 * x2
        x6 = x4 * x2
        sum = 720.0 + 720.0 * x + 360.0 * x2 + 120.0 * x2 * x + 30.0 * x4 + 6.0 * x4 * x + x6
        result.val = (val_infinity - 6.0 * sum * _exp(-x)) / x6 if x6 else _fdiv(val_infinity - 6.0 * sum * _exp(-x), x6)
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        result.val = (((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x)) / x if x else _fdiv((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x), x)) / x if x else _fdiv(((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x)) / x if x else _fdiv((((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x)) / x if x else _fdiv(((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x)) / x if x else _fdiv((val_infinity / x if x else _fdiv(val_infinity, x)) / x if x else _fdiv(val_infinity / x if x else _fdiv(val_infinity, x), x), x), x), x), x)
        result.err = 2.220446049250313e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_debye_1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_debye_2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_debye_3(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_3_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_3_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_debye_4(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_4_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_4_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_debye_5(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_5_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_5_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_debye_6(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_debye_6_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_debye_6_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
