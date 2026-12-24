"""Translated from interpolation/interp.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _nan
from .._types import gsl_interp

def gsl_interp_alloc(T, size):
    if size < T.min_size:
        gsl_error('insufficient number of points for interpolation type', 4)
        return None
    interp = gsl_interp()
    if interp is None:
        gsl_error('failed to allocate space for interp struct', 8)
        return None
    interp.type_ = T
    interp.size = size
    if interp.type_.alloc is None:
        interp.state = None
        return interp
    interp.state = interp.type_.alloc(size)
    if interp.state is None:
        gsl_error('failed to allocate space for interp state', 8)
        return None
    return interp

def gsl_interp_init(interp, x_array, y_array, size):
    x_array_b, x_array_o = x_array or _N
    if size != interp.size:
        gsl_error('data must match size of interpolation object', 4)
        return 4
    for i in range(1, size):
        if not x_array_b[x_array_o + (i - 1)] < x_array_b[x_array_o + i]:
            gsl_error('x values must be strictly increasing', 4)
            return 4
    interp.xmin = x_array_b[x_array_o]
    interp.xmax = x_array_b[x_array_o + (size - 1)]
    status = interp.type_.init(interp.state, x_array, y_array, size)
    return status

def gsl_interp_name(interp):
    return interp.type_.name

def gsl_interp_min_size(interp):
    return interp.type_.min_size

def gsl_interp_type_min_size(T):
    return T.min_size

def gsl_interp_free(interp):
    if not interp is not None:
        return
    if interp.type_.free is not None:
        interp.type_.free(interp.state)

def gsl_interp_eval_e(interp, xa, ya, x, a, y):
    if x < interp.xmin or x > interp.xmax:
        y[0][y[1]] = _nan
        return 1
    return interp.type_.eval(interp.state, xa, ya, interp.size, x, a, y)

def gsl_interp_eval(interp, xa, ya, x, a):
    y = [0.0]
    if x < interp.xmin or x > interp.xmax:
        gsl_error('interpolation error', 1)
        return _nan
    status = interp.type_.eval(interp.state, xa, ya, interp.size, x, a, (y, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return y[0]

def gsl_interp_eval_deriv_e(interp, xa, ya, x, a, dydx):
    if x < interp.xmin or x > interp.xmax:
        dydx[0][dydx[1]] = _nan
        return 1
    return interp.type_.eval_deriv(interp.state, xa, ya, interp.size, x, a, dydx)

def gsl_interp_eval_deriv(interp, xa, ya, x, a):
    dydx = [0.0]
    if x < interp.xmin or x > interp.xmax:
        gsl_error('interpolation error', 1)
        return _nan
    status = interp.type_.eval_deriv(interp.state, xa, ya, interp.size, x, a, (dydx, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return dydx[0]

def gsl_interp_eval_deriv2_e(interp, xa, ya, x, a, d2):
    if x < interp.xmin or x > interp.xmax:
        d2[0][d2[1]] = _nan
        return 1
    return interp.type_.eval_deriv2(interp.state, xa, ya, interp.size, x, a, d2)

def gsl_interp_eval_deriv2(interp, xa, ya, x, a):
    d2 = [0.0]
    if x < interp.xmin or x > interp.xmax:
        gsl_error('interpolation error', 1)
        return _nan
    status = interp.type_.eval_deriv2(interp.state, xa, ya, interp.size, x, a, (d2, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return d2[0]

def gsl_interp_eval_integ_e(interp, xa, ya, a, b, acc, result):
    if (a > b or a < interp.xmin) or b > interp.xmax:
        result[0][result[1]] = _nan
        return 1
    elif a == b:
        result[0][result[1]] = 0.0
        return 0
    return interp.type_.eval_integ(interp.state, xa, ya, interp.size, acc, a, b, result)

def gsl_interp_eval_integ(interp, xa, ya, a, b, acc):
    result = [0.0]
    if (a > b or a < interp.xmin) or b > interp.xmax:
        gsl_error('interpolation error', 1)
        return _nan
    elif a == b:
        return 0.0
    status = interp.type_.eval_integ(interp.state, xa, ya, interp.size, acc, a, b, (result, 0))
    if status != 0:
        gsl_error('interpolation error', status)
        return _nan
    return result[0]
from .._err import gsl_error
