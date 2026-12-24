"""Translated from integration/chebyshev2.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N
from .._types import gsl_integration_fixed_type

def chebyshev2_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    elif params.a >= params.b:
        gsl_error('lower integration limit must be smaller than upper limit', 1)
        return 1
    else:
        return 0

def chebyshev2_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    for i in range(n):
        diag_b[diag_o + i] = 0.0
        subdiag_b[subdiag_o + i] = 0.5
    params.zemu = 1.5707963267948966
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = 0.5
    params.be = 0.5
    return 0
chebyshev2_type = gsl_integration_fixed_type(chebyshev2_check, chebyshev2_init)
gsl_integration_fixed_chebyshev2 = chebyshev2_type
from .._err import gsl_error
