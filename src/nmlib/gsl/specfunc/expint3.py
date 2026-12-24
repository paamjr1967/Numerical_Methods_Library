"""Translated from specfunc/expint3.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _nan, _pow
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
expint3_data = [1.2691984142211261, -0.248846446384141, 0.08052622071723105, -0.02577273325196833, 0.007599878873073774, -0.002030695581940405, 0.00049083458669933, -0.000107682239142021, 2.155172626429e-05, -3.956705137384e-06, 6.699240933896e-07, -1.05132180807e-07, 1.5362580199e-08, -2.0990960364e-09, 2.692109538e-10, -3.25195242e-11, 3.7114816e-12, -4.013652e-13, 4.12334e-14, -4.0338e-15, 3.766e-16, -3.36e-17, 2.9e-18, -2e-19]
expint3_cs = cheb_series_struct((expint3_data, 0), 23, -1.0, 1.0, 15)
expint3a_data = [1.9270464955068274, -0.03492935652048138, 0.0014503383718983008, -8.925336718327903e-05, 7.0542392191184e-06, -6.671727454761e-07, 7.24267589982e-08, -8.7825825606e-09, 1.1672234428e-09, -1.676631281e-10, 2.57550158e-11, -4.1957888e-12, 7.201041e-13, -1.294906e-13, 2.4287e-14, -4.7331e-15, 9.5531e-16, -1.991e-16, 4.28e-17, -9.4e-18, 2.1e-18, -5e-19, 1e-19]
expint3a_cs = cheb_series_struct((expint3a_data, 0), 22, -1.0, 1.0, 10)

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

def gsl_sf_expint_3_e(x, result):
    val_infinity = 0.8929795115692493
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 9.688727123829349e-06:
        result.val = x
        result.err = 0.0
        return 0
    elif x <= 2.0:
        t = x * x * x / 4.0 - 1.0
        result_c = gsl_sf_result_struct()
        cheb_eval_e(expint3_cs, t, result_c)
        result.val = x * result_c.val
        result.err = x * result_c.err
        return 0
    elif x < _pow(36.04365338911715, 0.3333333333333333):
        t = _fdiv(16.0, x * x * x) - 1.0
        s = _fdiv(_exp(-x * x * x), 3.0 * x * x)
        result_c = gsl_sf_result_struct()
        cheb_eval_e(expint3a_cs, t, result_c)
        result.val = val_infinity - result_c.val * s
        result.err = val_infinity * 2.220446049250313e-16 + s * result_c.err
        return 0
    else:
        result.val = val_infinity
        result.err = val_infinity * 2.220446049250313e-16
        return 0

def gsl_sf_expint_3(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_3_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_3_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
