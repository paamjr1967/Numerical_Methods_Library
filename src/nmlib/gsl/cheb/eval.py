"""Translated from cheb/eval.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cheb_eval(cs, x):
    d1 = 0.0
    d2 = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    i = cs.order
    while i >= 1:
        temp = d1
        d1 = y2 * d1 - d2 + cs.c[0][cs.c[1] + i]
        d2 = temp
        i = i - 1 & 18446744073709551615
    return y * d1 - d2 + 0.5 * cs.c[0][cs.c[1]]

def gsl_cheb_eval_n(cs, n, x):
    d1 = 0.0
    d2 = 0.0
    eval_order = n if n < cs.order else cs.order
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    i = eval_order
    while i >= 1:
        temp = d1
        d1 = y2 * d1 - d2 + cs.c[0][cs.c[1] + i]
        d2 = temp
        i = i - 1 & 18446744073709551615
    return y * d1 - d2 + 0.5 * cs.c[0][cs.c[1]]

def gsl_cheb_eval_err(cs, x, result, abserr):
    d1 = 0.0
    d2 = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    absc = 0.0
    i = cs.order
    while i >= 1:
        temp = d1
        d1 = y2 * d1 - d2 + cs.c[0][cs.c[1] + i]
        d2 = temp
        i = i - 1 & 18446744073709551615
    result[0][result[1]] = y * d1 - d2 + 0.5 * cs.c[0][cs.c[1]]
    for i in range(cs.order + 1):
        absc += abs(cs.c[0][cs.c[1] + i])
    abserr[0][abserr[1]] = abs(cs.c[0][cs.c[1] + cs.order]) + absc * 2.220446049250313e-16
    return 0

def gsl_cheb_eval_n_err(cs, n, x, result, abserr):
    d1 = 0.0
    d2 = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    absc = 0.0
    eval_order = n if n < cs.order else cs.order
    i = eval_order
    while i >= 1:
        temp = d1
        d1 = y2 * d1 - d2 + cs.c[0][cs.c[1] + i]
        d2 = temp
        i = i - 1 & 18446744073709551615
    result[0][result[1]] = y * d1 - d2 + 0.5 * cs.c[0][cs.c[1]]
    for i in range(eval_order + 1):
        absc += abs(cs.c[0][cs.c[1] + i])
    abserr[0][abserr[1]] = abs(cs.c[0][cs.c[1] + eval_order]) + absc * 2.220446049250313e-16
    return 0

def gsl_cheb_eval_mode_e(cs, x, mode, result, abserr):
    d1 = 0.0
    d2 = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    absc = 0.0
    if mode & 7 == 0:
        eval_order = cs.order
    else:
        eval_order = cs.order_sp
    i = eval_order
    while i >= 1:
        temp = d1
        d1 = y2 * d1 - d2 + cs.c[0][cs.c[1] + i]
        d2 = temp
        i = i - 1 & 18446744073709551615
    result[0][result[1]] = y * d1 - d2 + 0.5 * cs.c[0][cs.c[1]]
    for i in range(eval_order + 1):
        absc += abs(cs.c[0][cs.c[1] + i])
    abserr[0][abserr[1]] = abs(cs.c[0][cs.c[1] + eval_order]) + absc * 2.220446049250313e-16
    return 0

def gsl_cheb_eval_mode(cs, x, mode):
    result = [0.0]
    abserr = [0.0]
    status = gsl_cheb_eval_mode_e(cs, x, mode, (result, 0), (abserr, 0))
    if status != 0:
        gsl_error('gsl_cheb_eval_mode', status)
        return result[0]
    return result[0]
from .._err import gsl_error
