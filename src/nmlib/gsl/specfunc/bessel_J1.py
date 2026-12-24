"""Translated from specfunc/bessel_J1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _sqrt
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
bj1_data = [-0.11726141513332787, -0.2536152183079064, 0.050127080984469566, -0.004631514809625081, 0.000247996229415914, -8.678948686278e-06, 2.14293917143e-07, -3.936093079e-09, 5.5911823e-11, -6.32761e-13, 5.84e-15, -4.4e-17]
bj1_cs = cheb_series_struct((bj1_data, 0), 11, -1.0, 1.0, 8)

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

def gsl_sf_bessel_J1_e(x, result):
    y = abs(x)
    if y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif y < 4.450147717014403e-308:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif y < 4.2146848510894035e-08:
        result.val = 0.5 * x
        result.err = 0.0
        return 0
    elif y < 4.0:
        c = gsl_sf_result_struct()
        cheb_eval_e(bj1_cs, 0.125 * y * y - 1.0, c)
        result.val = x * (0.25 + c.val)
        result.err = abs(x * c.err)
        return 0
    else:
        z = _fdiv(32.0, y * y) - 1.0
        ca = gsl_sf_result_struct()
        ct = gsl_sf_result_struct()
        sp = gsl_sf_result_struct()
        stat_ca = cheb_eval_e(_gsl_sf_bessel_amp_phase_bm1_cs, z, ca)
        stat_ct = cheb_eval_e(_gsl_sf_bessel_amp_phase_bth1_cs, z, ct)
        stat_sp = gsl_sf_bessel_sin_pi4_e(y, ct.val / y if y else _fdiv(ct.val, y), sp)
        sqrty = _sqrt(y)
        ampl = (0.75 + ca.val) / sqrty if sqrty else _fdiv(0.75 + ca.val, sqrty)
        result.val = (-ampl if x < 0.0 else ampl) * sp.val
        result.err = (abs(sp.val) * ca.err / sqrty if sqrty else _fdiv(abs(sp.val) * ca.err, sqrty)) + abs(ampl) * sp.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_ca if stat_ca != 0 else stat_ct if stat_ct != 0 else stat_sp if stat_sp != 0 else 0

def gsl_sf_bessel_J1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_J1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_J1_e(x, &result)', status)
        return result.val
    return result.val
from ..specfunc.bessel_amp_phase import _gsl_sf_bessel_amp_phase_bm1_cs, _gsl_sf_bessel_amp_phase_bth1_cs
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_sin_pi4_e
