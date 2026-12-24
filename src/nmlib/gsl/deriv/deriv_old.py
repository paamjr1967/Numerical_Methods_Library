"""Translated from deriv/deriv_old.c of the GNU Scientific Library 2.9.
Copyright (C) 2004, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow

def central_deriv(f, x, h, result, abserr_round, abserr_trunc):
    fm1 = f.function(x - h, f.params)
    fp1 = f.function(x + h, f.params)
    fmh = f.function(x - h / 2.0, f.params)
    fph = f.function(x + h / 2.0, f.params)
    r3 = 0.5 * (fp1 - fm1)
    r5 = 1.3333333333333333 * (fph - fmh) - 0.3333333333333333 * r3
    e3 = (abs(fp1) + abs(fm1)) * 2.220446049250313e-16
    e5 = 2.0 * (abs(fph) + abs(fmh)) * 2.220446049250313e-16 + e3
    dy = (abs(r3 / h if h else _fdiv(r3, h)) if abs(r3 / h if h else _fdiv(r3, h)) > abs(r5 / h if h else _fdiv(r5, h)) else abs(r5 / h if h else _fdiv(r5, h))) * (abs(x) / h if h else _fdiv(abs(x), h)) * 2.220446049250313e-16
    result[0][result[1]] = r5 / h if h else _fdiv(r5, h)
    abserr_trunc[0][abserr_trunc[1]] = abs((r5 - r3) / h if h else _fdiv(r5 - r3, h))
    abserr_round[0][abserr_round[1]] = abs(e5 / h if h else _fdiv(e5, h)) + dy

def gsl_deriv_central(f, x, h, result, abserr):
    r_0 = [0.0]
    round = [0.0]
    trunc_1 = [0.0]
    central_deriv(f, x, h, (r_0, 0), (round, 0), (trunc_1, 0))
    error = round[0] + trunc_1[0]
    if round[0] < trunc_1[0] and (round[0] > 0.0 and trunc_1[0] > 0.0):
        r_opt = [0.0]
        round_opt = [0.0]
        trunc_opt = [0.0]
        h_opt = h * _pow(_fdiv(round[0], 2.0 * trunc_1[0]), 0.3333333333333333)
        central_deriv(f, x, h_opt, (r_opt, 0), (round_opt, 0), (trunc_opt, 0))
        error_opt = round_opt[0] + trunc_opt[0]
        if error_opt < error and abs(r_opt[0] - r_0[0]) < 4.0 * error:
            r_0[0] = r_opt[0]
            error = error_opt
    result[0][result[1]] = r_0[0]
    abserr[0][abserr[1]] = error
    return 0

def forward_deriv(f, x, h, result, abserr_round, abserr_trunc):
    f1 = f.function(x + h / 4.0, f.params)
    f2 = f.function(x + h / 2.0, f.params)
    f3 = f.function(x + 0.75 * h, f.params)
    f4 = f.function(x + h, f.params)
    r2 = 2.0 * (f4 - f2)
    r4 = 7.333333333333333 * (f4 - f3) - 20.666666666666668 * (f3 - f2) + 17.333333333333332 * (f2 - f1)
    e4 = 41.34 * (abs(f4) + abs(f3) + abs(f2) + abs(f1)) * 2.220446049250313e-16
    dy = (abs(r2 / h if h else _fdiv(r2, h)) if abs(r2 / h if h else _fdiv(r2, h)) > abs(r4 / h if h else _fdiv(r4, h)) else abs(r4 / h if h else _fdiv(r4, h))) * abs(x / h if h else _fdiv(x, h)) * 2.220446049250313e-16
    result[0][result[1]] = r4 / h if h else _fdiv(r4, h)
    abserr_trunc[0][abserr_trunc[1]] = abs((r4 - r2) / h if h else _fdiv(r4 - r2, h))
    abserr_round[0][abserr_round[1]] = abs(e4 / h if h else _fdiv(e4, h)) + dy

def gsl_deriv_forward(f, x, h, result, abserr):
    r_0 = [0.0]
    round = [0.0]
    trunc_1 = [0.0]
    forward_deriv(f, x, h, (r_0, 0), (round, 0), (trunc_1, 0))
    error = round[0] + trunc_1[0]
    if round[0] < trunc_1[0] and (round[0] > 0.0 and trunc_1[0] > 0.0):
        r_opt = [0.0]
        round_opt = [0.0]
        trunc_opt = [0.0]
        h_opt = h * _pow(round[0] / trunc_1[0] if trunc_1[0] else _fdiv(round[0], trunc_1[0]), 0.5)
        forward_deriv(f, x, h_opt, (r_opt, 0), (round_opt, 0), (trunc_opt, 0))
        error_opt = round_opt[0] + trunc_opt[0]
        if error_opt < error and abs(r_opt[0] - r_0[0]) < 4.0 * error:
            r_0[0] = r_opt[0]
            error = error_opt
    result[0][result[1]] = r_0[0]
    abserr[0][abserr[1]] = error
    return 0

def gsl_deriv_backward(f, x, h, result, abserr):
    return gsl_deriv_forward(f, x, -h, result, abserr)
