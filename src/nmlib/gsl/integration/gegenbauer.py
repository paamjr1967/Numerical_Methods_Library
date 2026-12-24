"""Translated from integration/gegenbauer.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def gegenbauer_check(n, params):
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

def gegenbauer_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    diag_b[diag_o] = 0.0
    subdiag_b[subdiag_o] = _sqrt(_fdiv(1.0, 2.0 * params.alpha + 3.0))
    for i in range(1, n):
        diag_b[diag_o + i] = 0.0
        subdiag_b[subdiag_o + i] = _sqrt(_fdiv((i + 1.0) * (2.0 * params.alpha + i + 1.0), 4.0 * (params.alpha + i + 1.0) * (params.alpha + i + 1.0) - 1.0))
    params.zemu = _fdiv(1.772453850905516 * gsl_sf_gamma(params.alpha + 1.0), gsl_sf_gamma(params.alpha + 1.5))
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = params.alpha
    params.be = params.alpha
    return 0
gegenbauer_type = gsl_integration_fixed_type(gegenbauer_check, gegenbauer_init)
gsl_integration_fixed_gegenbauer = gegenbauer_type
from .._err import gsl_error
from ..specfunc.gamma_.gamma import gsl_sf_gamma
