"""Translated from interpolation/linear.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_interp_type

def linear_init(vstate, x_array, y_array, size):
    return 0

def linear_eval(vstate, x_array, y_array, size, x, a, y):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array_b[x_array_o + index]
    x_hi = x_array_b[x_array_o + (index + 1)]
    y_lo = y_array_b[y_array_o + index]
    y_hi = y_array_b[y_array_o + (index + 1)]
    dx = x_hi - x_lo
    if dx > 0.0:
        y[0][y[1]] = y_lo + ((x - x_lo) / dx if dx else _fdiv(x - x_lo, dx)) * (y_hi - y_lo)
        return 0
    else:
        y[0][y[1]] = 0.0
        return 4

def linear_eval_deriv(vstate, x_array, y_array, size, x, a, dydx):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array_b[x_array_o + index]
    x_hi = x_array_b[x_array_o + (index + 1)]
    y_lo = y_array_b[y_array_o + index]
    y_hi = y_array_b[y_array_o + (index + 1)]
    dx = x_hi - x_lo
    dy = y_hi - y_lo
    if dx > 0.0:
        dydx[0][dydx[1]] = dy / dx if dx else _fdiv(dy, dx)
        return 0
    else:
        dydx[0][dydx[1]] = 0.0
        return 4

def linear_eval_deriv2(vstate, x_array, y_array, size, x, a, y_pp):
    y_pp[0][y_pp[1]] = 0.0
    return 0

def linear_eval_integ(vstate, x_array, y_array, size, acc, a, b, result):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    if acc is not None:
        index_a = gsl_interp_accel_find(acc, x_array, size, a)
        index_b = gsl_interp_accel_find(acc, x_array, size, b)
    else:
        index_a = gsl_interp_bsearch(x_array, a, 0, size - 1 & 18446744073709551615)
        index_b = gsl_interp_bsearch(x_array, b, 0, size - 1 & 18446744073709551615)
    result[0][result[1]] = 0.0
    for i in range(index_a, index_b + 1):
        x_hi = x_array_b[x_array_o + (i + 1)]
        x_lo = x_array_b[x_array_o + i]
        y_lo = y_array_b[y_array_o + i]
        y_hi = y_array_b[y_array_o + (i + 1)]
        dx = x_hi - x_lo
        if dx != 0.0:
            if i == index_a or i == index_b:
                x1 = a if i == index_a else x_lo
                x2 = b if i == index_b else x_hi
                D = (y_hi - y_lo) / dx if dx else _fdiv(y_hi - y_lo, dx)
                result[0][result[1]] += (x2 - x1) * (y_lo + 0.5 * D * (x2 - x_lo + (x1 - x_lo)))
            else:
                result[0][result[1]] += 0.5 * dx * (y_lo + y_hi)
    return 0
linear_type = gsl_interp_type('linear', 2, None, linear_init, linear_eval, linear_eval_deriv, linear_eval_deriv2, linear_eval_integ, None)
gsl_interp_linear = linear_type
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
