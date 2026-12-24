"""Translated from integration/legendre.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def legendre_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    else:
        return 0

def legendre_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    for i in range(1, n + 1):
        diag_b[diag_o + (i - 1)] = 0.0
        subdiag_b[subdiag_o + (i - 1)] = _fdiv(float(i), _sqrt(4.0 * i * i - 1.0))
    params.zemu = 2.0
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = 0.0
    params.be = 0.0
    return 0
legendre_type = gsl_integration_fixed_type(legendre_check, legendre_init)
gsl_integration_fixed_legendre = legendre_type
from .._err import gsl_error
