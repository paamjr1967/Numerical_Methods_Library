"""Translated from specfunc/bessel_I1.c of the GNU Scientific Library 2.9.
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
bi1_data = [-0.001971713261099859, 0.4073488766754648, 0.03483899429995946, 0.001545394556300123, 4.1888521098377e-05, 7.64902676483e-07, 1.0042493924e-08, 9.9322077e-11, 7.6638e-13, 4.741e-15, 2.4e-17]
bi1_cs = cheb_series_struct((bi1_data, 0), 10, -1.0, 1.0, 10)
ai1_data = [-0.02846744181881479, -0.01922953231443221, -0.00061151858579437, -2.06997125335e-05, 8.58561914581e-06, 1.04949824671e-06, -2.9183389184e-07, -1.559378146e-08, 1.318012367e-08, -1.44842341e-09, -2.9085122e-10, 1.2663889e-10, -1.664947e-11, -1.66665e-12, 1.2426e-12, -2.7315e-13, 2.023e-14, 7.3e-15, -3.33e-15, 7.1e-16, -6e-17]
ai1_cs = cheb_series_struct((ai1_data, 0), 20, -1.0, 1.0, 11)
ai12_data = [0.02857623501828014, -0.00976109749136147, -0.00011058893876263, -3.88256480887e-06, -2.5122362377e-07, -2.631468847e-08, -3.83538039e-09, -5.5897433e-10, -1.897495e-11, 3.252602e-11, 1.41258e-11, 2.03564e-12, -7.1985e-13, -4.0836e-13, -2.101e-14, 4.273e-14, 1.041e-14, -3.82e-15, -1.86e-15, 3.3e-16, 2.8e-16, -3e-17]
ai12_cs = cheb_series_struct((ai12_data, 0), 21, -1.0, 1.0, 9)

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

def gsl_sf_bessel_I1_scaled_e(x, result):
    xmin = 4.450147717014403e-308
    x_small = 4.2146848510894035e-08
    y = abs(x)
    if y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif y < xmin:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif y < x_small:
        result.val = 0.5 * x
        result.err = 0.0
        return 0
    elif y <= 3.0:
        ey = _exp(-y)
        c = gsl_sf_result_struct()
        cheb_eval_e(bi1_cs, y * y / 4.5 - 1.0, c)
        result.val = x * ey * (0.875 + c.val)
        result.err = ey * c.err + y * 2.220446049250313e-16 * abs(result.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif y <= 8.0:
        sy = _sqrt(y)
        c = gsl_sf_result_struct()
        cheb_eval_e(ai1_cs, ((48.0 / y if y else _fdiv(48.0, y)) - 11.0) / 5.0, c)
        b = (0.375 + c.val) / sy if sy else _fdiv(0.375 + c.val, sy)
        s = 1.0 if x > 0.0 else -1.0
        result.val = s * b
        result.err = c.err / sy if sy else _fdiv(c.err, sy)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        sy = _sqrt(y)
        c = gsl_sf_result_struct()
        cheb_eval_e(ai12_cs, (16.0 / y if y else _fdiv(16.0, y)) - 1.0, c)
        b = (0.375 + c.val) / sy if sy else _fdiv(0.375 + c.val, sy)
        s = 1.0 if x > 0.0 else -1.0
        result.val = s * b
        result.err = c.err / sy if sy else _fdiv(c.err, sy)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_I1_e(x, result):
    xmin = 4.450147717014403e-308
    x_small = 4.2146848510894035e-08
    y = abs(x)
    if y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif y < xmin:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif y < x_small:
        result.val = 0.5 * x
        result.err = 0.0
        return 0
    elif y <= 3.0:
        c = gsl_sf_result_struct()
        cheb_eval_e(bi1_cs, y * y / 4.5 - 1.0, c)
        result.val = x * (0.875 + c.val)
        result.err = y * c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif y < 709.782712893384:
        ey = _exp(y)
        I1_scaled = gsl_sf_result_struct()
        gsl_sf_bessel_I1_scaled_e(x, I1_scaled)
        result.val = ey * I1_scaled.val
        result.err = ey * I1_scaled.err + y * 2.220446049250313e-16 * abs(result.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_bessel_I1_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_I1_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_I1_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_I1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_I1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_I1_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
