"""Translated from integration/hermite.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def hermite_check(n, params):
    if params.b <= 0.0:
        gsl_error('b must be positive', 1)
        return 1
    elif params.alpha <= -1.0:
        gsl_error('alpha must be > -1', 1)
        return 1
    else:
        return 0

def hermite_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    for i in range(1, n + 1):
        diag_b[diag_o + (i - 1)] = 0.0
        subdiag_b[subdiag_o + (i - 1)] = _sqrt(0.5 * (i + params.alpha * (i % 2)))
    params.zemu = gsl_sf_gamma(0.5 * (params.alpha + 1.0))
    params.shft = params.a
    params.slp = _fdiv(1.0, _sqrt(params.b))
    params.al = params.alpha
    params.be = 0.0
    return 0
hermite_type = gsl_integration_fixed_type(hermite_check, hermite_init)
gsl_integration_fixed_hermite = hermite_type
from .._err import gsl_error
from ..specfunc.gamma_.gamma import gsl_sf_gamma
