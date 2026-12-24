"""Translated from integration/exponential.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def exponential_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    elif params.a >= params.b:
        gsl_error('lower integration limit must be smaller than upper limit', 1)
        return 1
    elif params.alpha <= -1.0:
        gsl_error('alpha must be > -1', 1)
        return 1
    else:
        return 0

def exponential_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    a2i = params.alpha
    for i in range(1, n + 1):
        diag_b[diag_o + (i - 1)] = 0.0
        a2i += 2.0
        subdiag_b[subdiag_o + (i - 1)] = _fdiv(i + params.alpha * (i % 2), _sqrt(a2i * a2i - 1.0))
    params.zemu = _fdiv(2.0, params.alpha + 1.0)
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = params.alpha
    params.be = 0.0
    return 0
exponential_type = gsl_integration_fixed_type(exponential_check, exponential_init)
gsl_integration_fixed_exponential = exponential_type
from .._err import gsl_error
