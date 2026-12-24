"""Translated from specfunc/atanint.c of the GNU Scientific Library 2.9.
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
atanint_data = [1.9104036129623594, -0.041763514376567466, 0.0027539255078636742, -0.0002505180952624888, 2.666981285121171e-05, -3.11890514107001e-06, 3.8833853132249e-07, -5.057274584964e-08, 6.81225282949e-09, -9.4212561654e-10, 1.3307878816e-10, -1.912678075e-11, 2.7891262e-12, -4.117482e-13, 6.142987e-14, -9.24929e-15, 1.40387e-15, -2.146e-16, 3.301e-17, -5.11e-18, 7.9e-19]
atanint_cs = cheb_series_struct((atanint_data, 0), 20, -1.0, 1.0, 10)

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

def gsl_sf_atanint_e(x, result):
    ax = abs(x)
    sgn = float(1 if x >= 0.0 else -1)
    if ax == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ax < 7.450580596923828e-09:
        result.val = x
        result.err = 0.0
        return 0
    elif ax <= 1.0:
        t = 2.0 * (x * x - 0.5)
        result_c = gsl_sf_result_struct()
        cheb_eval_e(atanint_cs, t, result_c)
        result.val = x * result_c.val
        result.err = ax * result_c.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif ax < 67108864.0:
        t = 2.0 * (_fdiv(1.0, x * x) - 0.5)
        result_c = gsl_sf_result_struct()
        cheb_eval_e(atanint_cs, t, result_c)
        result.val = sgn * (1.5707963267948966 * _log(ax) + (result_c.val / ax if ax else _fdiv(result_c.val, ax)))
        result.err = (result_c.err / ax if ax else _fdiv(result_c.err, ax)) + abs(result.val * 2.220446049250313e-16)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        result.val = sgn * (1.5707963267948966 * _log(ax) + (1.0 / ax if ax else _fdiv(1.0, ax)))
        result.err = 2.0 * abs(result.val * 2.220446049250313e-16)
        return 0

def gsl_sf_atanint(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_atanint_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_atanint_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
