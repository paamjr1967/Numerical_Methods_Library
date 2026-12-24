"""Translated from integration/jacobi.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _pow, _sqrt
from .._types import gsl_integration_fixed_type

def jacobi_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    elif params.a >= params.b:
        gsl_error('lower integration limit must be smaller than upper limit', 1)
        return 1
    elif params.alpha <= -1.0 or params.beta <= -1.0:
        gsl_error('alpha and beta must be > -1', 1)
        return 1
    else:
        return 0

def jacobi_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    absum = params.beta + params.alpha
    abdiff = params.beta - params.alpha
    a2b2 = absum * abdiff
    diag_b[diag_o] = _fdiv(abdiff, absum + 2.0)
    subdiag_b[subdiag_o] = _fdiv(2.0 * _sqrt(_fdiv((params.alpha + 1.0) * (params.beta + 1.0), absum + 3.0)), absum + 2.0)
    for i in range(1, n):
        diag_b[diag_o + i] = _fdiv(a2b2, (absum + 2.0 * i) * (absum + 2.0 * i + 2.0))
        subdiag_b[subdiag_o + i] = _fdiv(_sqrt(_fdiv(4.0 * (i + 1.0) * (params.alpha + i + 1.0) * (params.beta + i + 1.0) * (absum + i + 1.0), _pow(absum + 2.0 * i + 2.0, 2.0) - 1.0)), absum + 2.0 * i + 2.0)
    params.zemu = _fdiv(_pow(2.0, absum + 1.0) * gsl_sf_gamma(params.alpha + 1.0) * gsl_sf_gamma(params.beta + 1.0), gsl_sf_gamma(absum + 2.0))
    params.shft = 0.5 * (params.b + params.a)
    params.slp = 0.5 * (params.b - params.a)
    params.al = params.alpha
    params.be = params.beta
    return 0
jacobi_type = gsl_integration_fixed_type(jacobi_check, jacobi_init)
gsl_integration_fixed_jacobi = jacobi_type
from .._err import gsl_error
from ..specfunc.gamma_.gamma import gsl_sf_gamma
