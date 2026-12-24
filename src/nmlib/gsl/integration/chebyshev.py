"""Translated from integration/chebyshev.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N
from .._types import gsl_integration_fixed_type

def chebyshev_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    elif params.a >= params.b:
        gsl_error('lower integration limit must be smaller than upper limit', 1)
        return 1
    else:
        return 0

def chebyshev_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    diag_b[diag_o] = 0.0
    subdiag_b[subdiag_o] = 0.7071067811865476
    for i in range(1, n):
        diag_b[diag_o + i] = 0.0
        subdiag_b[subdiag_o + i] = 0.5
    params.zemu = 3.141592653589793
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = -0.5
    params.be = -0.5
    return 0
chebyshev_type = gsl_integration_fixed_type(chebyshev_check, chebyshev_init)
gsl_integration_fixed_chebyshev = chebyshev_type
from .._err import gsl_error
