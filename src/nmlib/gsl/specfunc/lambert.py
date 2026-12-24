"""Translated from specfunc/lambert.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _sqrt
from .._types import gsl_sf_result_struct
_series_eval_c = [-1.0, 2.331643981597124, -1.8121878856393634, 1.9366311144923598, -2.3535512018816145, 3.0668589010506317, -4.175335600258177, 5.858023729874774, -8.401032217523978, 12.25075350131446, -18.10069701247244, 27.029044799010563]
_gsl_sf_lambert_W0_e_MAX_ITERS = 10
_gsl_sf_lambert_Wm1_e_MAX_ITERS = 32

def halley_iteration(x, w_initial, max_iters, result):
    w = w_initial
    for i in range(max_iters):
        e = _exp(w)
        p = w + 1.0
        t = w * e - x
        if w > 0.0:
            t = (t / p if p else _fdiv(t, p)) / e if e else _fdiv(t / p if p else _fdiv(t, p), e)
        else:
            t = _fdiv(t, e * p - (0.5 * (p + 1.0) * t / p if p else _fdiv(0.5 * (p + 1.0) * t, p)))
        w -= t
        tol = 2.220446049250313e-15 * (abs(w) if abs(w) > _fdiv(1.0, abs(p) * e) else _fdiv(1.0, abs(p) * e))
        if abs(t) < tol:
            result.val = w
            result.err = 2.0 * tol
            return 0
    result.val = w
    result.err = abs(w)
    return 11

def series_eval(r):
    t_8 = _series_eval_c[8] + r * (_series_eval_c[9] + r * (_series_eval_c[10] + r * _series_eval_c[11]))
    t_5 = _series_eval_c[5] + r * (_series_eval_c[6] + r * (_series_eval_c[7] + r * t_8))
    t_1 = _series_eval_c[1] + r * (_series_eval_c[2] + r * (_series_eval_c[3] + r * (_series_eval_c[4] + r * t_5)))
    return _series_eval_c[0] + r * t_1

def gsl_sf_lambert_W0_e(x, result):
    one_over_E = 0.36787944117144233
    q = x + one_over_E
    if x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif abs(x) < 1e-05:
        result.val = x * (1.0 + x * (-1.0 + x * (1.5 + x * (-2.6666666666666665 + x * (5.208333333333333 + x * -10.8)))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif q < 0.0:
        result.val = -1.0
        result.err = _sqrt(-q)
        return 1
    elif q == 0.0:
        result.val = -1.0
        result.err = 2.220446049250313e-16
        return 0
    elif q < 0.001:
        r = _sqrt(q)
        result.val = series_eval(r)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        if x < 1.0:
            p = _sqrt(5.43656365691809 * q)
            w = -1.0 + p * (1.0 + p * (-0.3333333333333333 + p * 11.0 / 72.0))
        else:
            w = _log(x)
            if x > 3.0:
                w -= _log(w)
        return halley_iteration(x, w, _gsl_sf_lambert_W0_e_MAX_ITERS, result)

def gsl_sf_lambert_Wm1_e(x, result):
    if x > 0.0:
        return gsl_sf_lambert_W0_e(x, result)
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        one_over_E = 0.36787944117144233
        q = x + one_over_E
        if q < 0.0:
            result.val = -1.0
            result.err = _sqrt(-q)
            return 1
        if x < -1e-06:
            r = -_sqrt(q)
            w = series_eval(r)
            if q < 0.003:
                result.val = w
                result.err = 1.1102230246251565e-15 * abs(w)
                return 0
        else:
            L_1 = _log(-x)
            L_2 = _log(-L_1)
            w = L_1 - L_2 + (L_2 / L_1 if L_1 else _fdiv(L_2, L_1))
        return halley_iteration(x, w, _gsl_sf_lambert_Wm1_e_MAX_ITERS, result)

def gsl_sf_lambert_W0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lambert_W0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lambert_W0_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_lambert_Wm1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lambert_Wm1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lambert_Wm1_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
