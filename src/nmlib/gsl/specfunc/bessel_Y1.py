"""Translated from specfunc/bessel_Y1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _inf, _log, _nan, _sqrt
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
by1_data = [0.032080471006119084, 1.2627078974335004, 0.006499961899923175, -0.08936164528860505, 0.013250881221757096, -0.0008979059119648352, 3.647361487958306e-05, -1.001374381666e-06, 1.99453965739e-08, -3.0230656018e-10, 3.60987815e-12, -3.487488e-14, 2.7838e-16, -1.86e-18]
by1_cs = cheb_series_struct((by1_data, 0), 13, -1.0, 1.0, 10)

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

def gsl_sf_bessel_Y1_e(x, result):
    two_over_pi = 0.6366197723675814
    xmin = 3.4955910317148133e-308
    x_small = 2.9802322387695312e-08
    xmax = 4503599627370496.0
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < xmin:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < x_small:
        lnterm = _log(0.5 * x)
        J1 = gsl_sf_result_struct()
        c = gsl_sf_result_struct()
        status = gsl_sf_bessel_J1_e(x, J1)
        cheb_eval_e(by1_cs, -1.0, c)
        result.val = two_over_pi * lnterm * J1.val + ((0.5 + c.val) / x if x else _fdiv(0.5 + c.val, x))
        result.err = abs(lnterm) * (abs(2.220446049250313e-16 * J1.val) + J1.err) + (c.err / x if x else _fdiv(c.err, x))
        return status
    elif x < 4.0:
        lnterm = _log(0.5 * x)
        J1 = gsl_sf_result_struct()
        c = gsl_sf_result_struct()
        cheb_eval_e(by1_cs, 0.125 * x * x - 1.0, c)
        status = gsl_sf_bessel_J1_e(x, J1)
        result.val = two_over_pi * lnterm * J1.val + ((0.5 + c.val) / x if x else _fdiv(0.5 + c.val, x))
        result.err = abs(lnterm) * (abs(2.220446049250313e-16 * J1.val) + J1.err) + (c.err / x if x else _fdiv(c.err, x))
        return status
    elif x < xmax:
        z = _fdiv(32.0, x * x) - 1.0
        ca = gsl_sf_result_struct()
        ct = gsl_sf_result_struct()
        cp = gsl_sf_result_struct()
        stat_ca = cheb_eval_e(_gsl_sf_bessel_amp_phase_bm1_cs, z, ca)
        stat_ct = cheb_eval_e(_gsl_sf_bessel_amp_phase_bth1_cs, z, ct)
        stat_cp = gsl_sf_bessel_cos_pi4_e(x, ct.val / x if x else _fdiv(ct.val, x), cp)
        sqrtx = _sqrt(x)
        ampl = (0.75 + ca.val) / sqrtx if sqrtx else _fdiv(0.75 + ca.val, sqrtx)
        result.val = -ampl * cp.val
        result.err = (abs(cp.val) * ca.err / sqrtx if sqrtx else _fdiv(abs(cp.val) * ca.err, sqrtx)) + abs(ampl) * cp.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_ca if stat_ca != 0 else stat_ct if stat_ct != 0 else stat_cp if stat_cp != 0 else 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_bessel_Y1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Y1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Y1_e(x, &result)', status)
        return result.val
    return result.val
from ..specfunc.bessel_amp_phase import _gsl_sf_bessel_amp_phase_bm1_cs, _gsl_sf_bessel_amp_phase_bth1_cs
from .._err import gsl_error
from ..specfunc.bessel_J1 import gsl_sf_bessel_J1_e
from ..specfunc.bessel import gsl_sf_bessel_cos_pi4_e
