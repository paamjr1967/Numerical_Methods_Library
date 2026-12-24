"""Translated from specfunc/bessel_Y0.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _log, _nan, _sqrt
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
by0_data = [-0.011277839392865573, -0.12834523756042035, -0.10437884799794249, 0.023662749183969694, -0.002090391647700486, 0.000103975453939057, -3.369747162423e-06, 7.7293842676e-08, -1.324976772e-09, 1.7648232e-11, -1.88105e-13, 1.641e-15, -1.1e-17]
by0_cs = cheb_series_struct((by0_data, 0), 12, -1.0, 1.0, 8)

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

def gsl_sf_bessel_Y0_e(x, result):
    two_over_pi = 0.6366197723675814
    xmax = 4503599627370496.0
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.0:
        J0 = gsl_sf_result_struct()
        c = gsl_sf_result_struct()
        stat_J0 = gsl_sf_bessel_J0_e(x, J0)
        cheb_eval_e(by0_cs, 0.125 * x * x - 1.0, c)
        result.val = two_over_pi * (-0.6931471805599453 + _log(x)) * J0.val + 0.375 + c.val
        result.err = 4.440892098500626e-16 * abs(result.val) + c.err
        return stat_J0
    elif x < xmax:
        z = _fdiv(32.0, x * x) - 1.0
        c1 = gsl_sf_result_struct()
        c2 = gsl_sf_result_struct()
        sp = gsl_sf_result_struct()
        stat_c1 = cheb_eval_e(_gsl_sf_bessel_amp_phase_bm0_cs, z, c1)
        stat_c2 = cheb_eval_e(_gsl_sf_bessel_amp_phase_bth0_cs, z, c2)
        stat_sp = gsl_sf_bessel_sin_pi4_e(x, c2.val / x if x else _fdiv(c2.val, x), sp)
        sqrtx = _sqrt(x)
        ampl = (0.75 + c1.val) / sqrtx if sqrtx else _fdiv(0.75 + c1.val, sqrtx)
        result.val = ampl * sp.val
        result.err = (abs(sp.val) * c1.err / sqrtx if sqrtx else _fdiv(abs(sp.val) * c1.err, sqrtx)) + abs(ampl) * sp.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_sp if stat_sp != 0 else stat_c1 if stat_c1 != 0 else stat_c2 if stat_c2 != 0 else 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_bessel_Y0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Y0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Y0_e(x, &result)', status)
        return result.val
    return result.val
from ..specfunc.bessel_amp_phase import _gsl_sf_bessel_amp_phase_bm0_cs, _gsl_sf_bessel_amp_phase_bth0_cs
from .._err import gsl_error
from ..specfunc.bessel_J0 import gsl_sf_bessel_J0_e
from ..specfunc.bessel import gsl_sf_bessel_sin_pi4_e
