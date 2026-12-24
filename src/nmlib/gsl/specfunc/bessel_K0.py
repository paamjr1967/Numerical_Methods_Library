"""Translated from specfunc/bessel_K0.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2016 Pavel Holoborodko, Patrick Alken
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _log, _nan, _sqrt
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
k0_poly = [0.11593151565841245, 0.27898287891460316, 0.02524892993216122, 0.0008460350907213658, 1.4914719243067802e-05, 1.6271068931224553e-07, 1.2082660336282566e-09, 6.611710467225418e-12]
i0_poly = [1.0, 0.24999999999999822, 0.02777777777789215, 0.0017361111083544591, 6.944447604707243e-05, 1.9288265756466775e-06, 3.9908220583262195e-08]
ak0_data = [-0.03287378670946501, -0.04493690577102369, 0.002981499920043081, -0.00030369364939618793, 3.910855693076468e-05, -5.86872422399216e-06, 9.82873709937322e-07, -1.7897864505565116e-07, 3.4833230684524097e-08, -7.159092104625466e-09, 1.540199300489195e-09, -3.445554855791942e-10, 7.973561017837531e-11, -1.9009096891306974e-11, 4.652956093041146e-12, -1.1661428743347078e-12, 2.985543752185969e-13, -7.792769795122921e-14, 2.070274671689484e-14, -5.5898786039382535e-15, 1.5320296595064691e-15, -4.2573753671218817e-16, 1.198402385013574e-16, -3.414073467625024e-17]
ak0_cs = cheb_series_struct((ak0_data, 0), 23, -1.0, 1.0, 10)
ak02_data = [-0.012018698263075922, -0.009174852691025696, 0.00014445509317750059, -4.01361417543571e-06, 1.5678318108523108e-07, -7.770110438521738e-09, 4.6111825761797177e-10, -3.158592997860566e-11, 2.435018039365041e-12, -2.0743313873983479e-13, 1.925787280589917e-14, -1.927554805838956e-15, 2.0621980291978182e-16, -2.3416851175792425e-17]
ak02_cs = cheb_series_struct((ak02_data, 0), 13, -1.0, 1.0, 8)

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

def gsl_sf_bessel_K0_scaled_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.0:
        lx = _log(x)
        ex = _exp(x)
        x2 = x * x
        result.val = ex * (gsl_poly_eval((k0_poly, 0), 8, x2) - lx * (1.0 + 0.25 * x2 * gsl_poly_eval((i0_poly, 0), 7, 0.25 * x2)))
        result.err = ex * (1.6 + abs(lx) * 0.6) * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x <= 8.0:
        sx = _sqrt(x)
        c = gsl_sf_result_struct()
        cheb_eval_e(ak0_cs, ((16.0 / x if x else _fdiv(16.0, x)) - 9.0) / 7.0, c)
        result.val = (1.203125 + c.val) / sx if sx else _fdiv(1.203125 + c.val, sx)
        result.err = c.err / sx if sx else _fdiv(c.err, sx)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        sx = _sqrt(x)
        c = gsl_sf_result_struct()
        cheb_eval_e(ak02_cs, (16.0 / x if x else _fdiv(16.0, x)) - 1.0, c)
        result.val = (1.25 + c.val) / sx if sx else _fdiv(1.25 + c.val, sx)
        result.err = (c.err + 2.220446049250313e-16) / sx if sx else _fdiv(c.err + 2.220446049250313e-16, sx)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_K0_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.0:
        lx = _log(x)
        x2 = x * x
        result.val = gsl_poly_eval((k0_poly, 0), 8, x2) - lx * (1.0 + 0.25 * x2 * gsl_poly_eval((i0_poly, 0), 7, 0.25 * x2))
        result.err = (1.6 + abs(lx) * 0.6) * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        K0_scaled = gsl_sf_result_struct()
        stat_K0 = gsl_sf_bessel_K0_scaled_e(x, K0_scaled)
        stat_e = gsl_sf_exp_mult_err_e(-x, 2.220446049250313e-16 * abs(x), K0_scaled.val, K0_scaled.err, result)
        return stat_e if stat_e != 0 else stat_K0 if stat_K0 != 0 else 0

def gsl_sf_bessel_K0_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_K0_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_K0_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_K0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_K0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_K0_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..poly.eval import gsl_poly_eval
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
