"""Translated from specfunc/bessel_J0.c of the GNU Scientific Library 2.9.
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
bj0_data = [0.10025416196893913, -0.6652230077644051, 0.2489837034982813, -0.03325272317003577, 0.0023114179304694017, -9.9112774199508e-05, 2.8916708643998e-06, -6.1210858663e-08, 9.838650793e-10, -1.24235515e-11, 1.265433e-13, -1.0619e-15, 7.4e-18]
bj0_cs = cheb_series_struct((bj0_data, 0), 12, -1.0, 1.0, 9)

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

def gsl_sf_bessel_J0_e(x, result):
    y = abs(x)
    if y < 2.9802322387695312e-08:
        result.val = 1.0
        result.err = y * y
        return 0
    elif y <= 4.0:
        return cheb_eval_e(bj0_cs, 0.125 * y * y - 1.0, result)
    else:
        z = _fdiv(32.0, y * y) - 1.0
        ca = gsl_sf_result_struct()
        ct = gsl_sf_result_struct()
        cp = gsl_sf_result_struct()
        stat_ca = cheb_eval_e(_gsl_sf_bessel_amp_phase_bm0_cs, z, ca)
        stat_ct = cheb_eval_e(_gsl_sf_bessel_amp_phase_bth0_cs, z, ct)
        stat_cp = gsl_sf_bessel_cos_pi4_e(y, ct.val / y if y else _fdiv(ct.val, y), cp)
        sqrty = _sqrt(y)
        ampl = (0.75 + ca.val) / sqrty if sqrty else _fdiv(0.75 + ca.val, sqrty)
        result.val = ampl * cp.val
        result.err = (abs(cp.val) * ca.err / sqrty if sqrty else _fdiv(abs(cp.val) * ca.err, sqrty)) + abs(ampl) * cp.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_ca if stat_ca != 0 else stat_ct if stat_ct != 0 else stat_cp if stat_cp != 0 else 0

def gsl_sf_bessel_J0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_J0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_J0_e(x, &result)', status)
        return result.val
    return result.val
from ..specfunc.bessel_amp_phase import _gsl_sf_bessel_amp_phase_bm0_cs, _gsl_sf_bessel_amp_phase_bth0_cs
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_cos_pi4_e
