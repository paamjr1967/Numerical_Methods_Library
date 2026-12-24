"""Translated from specfunc/clausen.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _log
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
aclaus_data = [2.1426943637666884, 0.07233242812212579, 0.0010164247502115115, 3.245250328531645e-05, 1.33315187571472e-06, 6.213240591653e-08, 3.13004135337e-09, 1.6635723056e-10, 9.19659293e-12, 5.2400462e-13, 3.05804e-14, 1.8197e-15, 1.1e-16, 6.8e-18, 4e-19]
aclaus_cs = cheb_series_struct((aclaus_data, 0), 14, -1.0, 1.0, 8)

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

def gsl_sf_clausen_e(x, result):
    x = [x]
    x_cut = 4.681337853654911e-08
    sgn = 1.0
    if x[0] < 0.0:
        x[0] = -x[0]
        sgn = -1.0
    status_red = gsl_sf_angle_restrict_pos_e((x, 0))
    if x[0] > 3.141592653589793:
        p0 = 6.28125
        p1 = 0.001935307179586477
        x[0] = p0 - x[0] + p1
        sgn = -sgn
    if x[0] == 0.0:
        result.val = 0.0
        result.err = 0.0
    elif x[0] < x_cut:
        result.val = x[0] * (1.0 - _log(x[0]))
        result.err = x[0] * 2.220446049250313e-16
    else:
        t = 2.0 * (x[0] * x[0] / 9.869604401089358 - 0.5)
        result_c = gsl_sf_result_struct()
        cheb_eval_e(aclaus_cs, t, result_c)
        result.val = x[0] * (result_c.val - _log(x[0]))
        result.err = x[0] * (result_c.err + 2.220446049250313e-16)
    result.val *= sgn
    return status_red

def gsl_sf_clausen(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_clausen_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_clausen_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.trig import gsl_sf_angle_restrict_pos_e
