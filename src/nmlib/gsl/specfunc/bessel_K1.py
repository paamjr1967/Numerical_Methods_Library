"""Translated from specfunc/bessel_K1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2016 Pavel Holoborodko, Patrick Alken
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _log, _nan, _sqrt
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
k1_poly = [-0.3079657578292062, -0.08537071972865078, -0.004642182766471561, -0.00011253607036630426, -1.5592887702110907e-06, -1.4030163679125935e-08, -8.871899864033683e-11, -4.161432358022154e-13, -1.5261293392975542e-15]
i1_poly = [0.08333333333333333, 0.0069444444444467955, 0.0003472222221123045, 1.1574075952009843e-05, 2.755587000208818e-07, 4.972438616412853e-09] + [0.0] * 1
ak1_data = [0.20799686800141826, 0.16258156501788149, -0.005870704235188637, 0.0004950215201157895, -5.78958347598557e-05, 8.186146102093347e-06, -1.3160483200948727e-06, 2.325460315201012e-07, -4.42206518311558e-08, 8.921639948831004e-09, -1.8904627052698342e-09, 4.175688081085047e-10, -9.559123617913757e-11, 2.2576935315386777e-11, -5.481280002111585e-12, 1.3638612254644192e-12, -3.4693669056598643e-13, 9.00354564415706e-14, -2.3795057777625444e-14, 6.394475039640253e-15, -1.7449836349232205e-15, 4.829945479892904e-16, -1.354609278054456e-16, 3.8460427444677724e-17, -1.1045685612258131e-17]
ak1_cs = cheb_series_struct((ak1_data, 0), 24, -1.0, 1.0, 9)
ak12_data = [0.06379308343739001, 0.02832887813049721, -0.00024753706739052506, 5.771972451607249e-06, -2.0689392195365484e-07, 9.739983441381804e-09, -5.585336140380625e-10, 3.7329966340461855e-11, -2.8250519610232256e-12, 2.372019002484144e-13, -2.176677387991754e-14, 2.1579141616160325e-15, -2.290196930718269e-16, 2.582885729823275e-17]
ak12_cs = cheb_series_struct((ak12_data, 0), 13, -1.0, 1.0, 7)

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

def gsl_sf_bessel_K1_scaled_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.450147717014403e-308:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < 1.0:
        lx = _log(x)
        ex = _exp(x)
        x2 = x * x
        t = 0.25 * x2
        i1 = 0.5 * x * (1.0 + t * (0.5 + t * gsl_poly_eval((i1_poly, 0), 6, t)))
        result.val = ex * (x2 * gsl_poly_eval((k1_poly, 0), 9, x2) + x * lx * i1 + 1.0) / x if x else _fdiv(ex * (x2 * gsl_poly_eval((k1_poly, 0), 9, x2) + x * lx * i1 + 1.0), x)
        result.err = ex * (1.6 + abs(lx) * 0.6) * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x <= 8.0:
        sx = _sqrt(x)
        c = gsl_sf_result_struct()
        cheb_eval_e(ak1_cs, ((16.0 / x if x else _fdiv(16.0, x)) - 9.0) / 7.0, c)
        result.val = (1.375 + c.val) / sx if sx else _fdiv(1.375 + c.val, sx)
        result.err = c.err / sx if sx else _fdiv(c.err, sx)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        sx = _sqrt(x)
        c = gsl_sf_result_struct()
        cheb_eval_e(ak12_cs, (16.0 / x if x else _fdiv(16.0, x)) - 1.0, c)
        result.val = (1.25 + c.val) / sx if sx else _fdiv(1.25 + c.val, sx)
        result.err = c.err / sx if sx else _fdiv(c.err, sx)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_K1_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.450147717014403e-308:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < 1.0:
        lx = _log(x)
        x2 = x * x
        t = 0.25 * x2
        i1 = 0.5 * x * (1.0 + t * (0.5 + t * gsl_poly_eval((i1_poly, 0), 6, t)))
        result.val = (x2 * gsl_poly_eval((k1_poly, 0), 9, x2) + x * lx * i1 + 1.0) / x if x else _fdiv(x2 * gsl_poly_eval((k1_poly, 0), 9, x2) + x * lx * i1 + 1.0, x)
        result.err = (1.6 + abs(lx) * 0.6) * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        K1_scaled = gsl_sf_result_struct()
        stat_K1 = gsl_sf_bessel_K1_scaled_e(x, K1_scaled)
        stat_e = gsl_sf_exp_mult_err_e(-x, 0.0, K1_scaled.val, K1_scaled.err, result)
        result.err = abs(result.val) * (2.220446049250313e-16 * abs(x) + (K1_scaled.err / K1_scaled.val if K1_scaled.val else _fdiv(K1_scaled.err, K1_scaled.val)))
        return stat_e if stat_e != 0 else stat_K1 if stat_K1 != 0 else 0

def gsl_sf_bessel_K1_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_K1_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_K1_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_K1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_K1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_K1_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..poly.eval import gsl_poly_eval
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
