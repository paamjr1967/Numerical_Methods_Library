"""Translated from integration/laguerre.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt
from .._types import gsl_integration_fixed_type

def laguerre_check(n, params):
    if params.b <= 0.0:
        gsl_error('b must be positive', 1)
        return 1
    elif params.alpha <= -1.0:
        gsl_error('alpha must be > -1', 1)
        return 1
    else:
        return 0

def laguerre_init(n, diag, subdiag, params):
    diag_b, diag_o = diag or _N
    subdiag_b, subdiag_o = subdiag or _N
    for i in range(n):
        diag_b[diag_o + i] = 2.0 * i + 1.0 + params.alpha
        subdiag_b[subdiag_o + i] = _sqrt((i + 1.0) * (params.alpha + i + 1.0))
    params.zemu = gsl_sf_gamma(params.alpha + 1.0)
    params.shft = params.a
    params.slp = 1.0 / params.b if params.b else _fdiv(1.0, params.b)
    params.al = params.alpha
    params.be = 0.0
    return 0
laguerre_type = gsl_integration_fixed_type(laguerre_check, laguerre_init)
gsl_integration_fixed_laguerre = laguerre_type
from .._err import gsl_error
from ..specfunc.gamma_.gamma import gsl_sf_gamma
