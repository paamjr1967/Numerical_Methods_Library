"""Translated from integration/rational.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Konrad Griessinger, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def rational_check(n, params):
    if abs(params.b - params.a) <= 2.220446049250313e-16:
        gsl_error('|b - a| too small', 1)
        return 1
    elif params.alpha <= -1.0:
        gsl_error('alpha must be > -1', 1)
        return 1
    elif (params.beta >= 0.0 or params.alpha + params.beta + 2 * n >= 0.0) or 0.0 >= params.alpha + 2 * n:
        gsl_error('beta < alpha + beta + 2n < 0 is required', 1)
        return 1
    elif params.a + params.b <= 0.0:
        gsl_error('a + b <= 0 is not allowed', 1)
        return 1
    else:
        return 0

def rational_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    absum = params.beta + params.alpha
    a1 = params.alpha + 1.0
    aba1 = absum * a1
    ab2i = absum + 2.0
    diag_b[diag_o] = _fdiv(-a1, absum + 2.0)
    subdiag_b[subdiag_o] = _sqrt(_fdiv(-diag_b[diag_o] * (params.beta + 1.0), (absum + 2.0) * (absum + 3.0)))
    for i in range(1, n - 1 & 18446744073709551615):
        ab2i += 2.0
        diag_b[diag_o + i] = _fdiv(-aba1 - 2.0 * i * (absum + i + 1.0), ab2i * (ab2i - 2.0))
        subdiag_b[subdiag_o + i] = _sqrt(_fdiv(_fdiv(_fdiv((i + 1.0) * (params.alpha + i + 1.0), ab2i - 1.0) * (params.beta + i + 1.0), ab2i * ab2i) * (absum + i + 1.0), ab2i + 1.0))
    diag_b[diag_o + (n - 1)] = _fdiv(-aba1 - 2.0 * (n - 1.0) * (absum + n), (absum + 2.0 * n) * (absum + 2.0 * n - 2.0))
    subdiag_b[subdiag_o + (n - 1)] = 0.0
    params.zemu = _fdiv(gsl_sf_gamma(params.alpha + 1.0) * gsl_sf_gamma(-absum - 1.0), gsl_sf_gamma(-params.beta))
    params.shft = params.a
    params.slp = params.b + params.a
    params.al = params.alpha
    params.be = params.beta
    return 0
rational_type = gsl_integration_fixed_type(rational_check, rational_init)
gsl_integration_fixed_rational = rational_type
from .._err import gsl_error
from ..specfunc.gamma_.gamma import gsl_sf_gamma
