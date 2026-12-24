"""Translated from specfunc/erf/erf.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _erf, _exp, _fdiv
from ..._types import gsl_dd, gsl_sf_result_struct

def gsl_sf_erf_e(x, result):
    result.val = _erf(x)
    result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_erf_Z_e(x, result):
    zero_x = 38.58015760902842
    scale_K = 48
    ax = abs(x)
    sq = gsl_dd()
    if ax >= zero_x:
        result.val = 0.0
        result.err = 5e-324
        return 0
    sq = gsl_dd_two_prod(ax, ax)
    h = sq.hi
    r = sq.lo
    if ax < 35.0:
        result.val = 0.3989422804014327 * _exp(-0.5 * h) * _exp(-0.5 * r)
        result.err = 1.7763568394002505e-15 * abs(result.val)
        if result.err == 0.0 and result.val != 0.0:
            result.err = 5e-324
        return 0
    else:
        e1 = _exp(float(scale_K) * 0.6931471803691238 - 0.5 * h)
        e2 = _exp(float(scale_K) * 1.9082149292705877e-10 - 0.5 * r)
        result.val = gsl_ldexp(0.3989422804014327 * e1 * e2, -scale_K)
        result.err = 2.6645352591003757e-15 * abs(result.val)
        if result.err == 0.0 and result.val != 0.0:
            result.err = 5e-324
        return 0

def gsl_sf_erf_Q_e(x, result):
    if x == 0.0:
        result.val = 0.5
        result.err = 0.0
        return 0
    if x < 0.0:
        r = gsl_sf_result_struct()
        status = erf_Q_positive(-x, r)
        if status:
            return status
        result.val = 1.0 - r.val
        result.err = r.err + 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        return erf_Q_positive(x, result)

def gsl_sf_hazard_e(x, result):
    r = gsl_sf_result_struct()
    s = gsl_sf_result_struct()
    if x == 0.0:
        result.val = 0.7978845608028654
        result.err = 0.0
        return 0
    if x < 0.0:
        status = gsl_sf_erf_Z_e(x, r)
        if status:
            return status
        status = gsl_sf_erf_Q_e(x, s)
        if status:
            return status
        result.val = r.val / s.val if s.val else _fdiv(r.val, s.val)
        if r.val != 0.0:
            result.err = abs(result.val) * (_fdiv(r.err, abs(r.val)) + _fdiv(s.err, abs(s.val))) + 8.881784197001252e-16 * abs(result.val)
        else:
            result.err = _fdiv(r.err, abs(s.val)) + 8.881784197001252e-16 * abs(result.val)
        if result.err == 0.0 and result.val != 0.0:
            result.err = 5e-324
        return 0
    else:
        if x >= 200000000.0:
            result.val = x
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        z = x * 0.7071067811865476
        status = gsl_sf_erfcx_e(z, r)
        if status:
            return status
        result.val = 0.7978845608028654 / r.val if r.val else _fdiv(0.7978845608028654, r.val)
        result.err = abs(result.val) * _fdiv(r.err, abs(r.val)) + 8.881784197001252e-16 * abs(result.val)
        return 0

def gsl_sf_erf(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_erf_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_erf_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_erf_Z(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_erf_Z_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_erf_Z_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_erf_Q(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_erf_Q_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_erf_Q_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hazard(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hazard_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_hazard_e(x, &result)', status)
        return result.val
    return result.val

def exp_half_residual(r):
    u = -0.5 * r
    return 1.0 + u + 0.5 * u * u

def scaled_exp_half_square(h, r, erfcx):
    scale_K = 80
    u = float(scale_K) * 1.9082149292705877e-10 - 0.5 * r
    e1 = _exp(float(scale_K) * 0.6931471803691238 - 0.5 * h)
    e2 = 1.0 + u + 0.5 * u * u
    return gsl_ldexp(0.5 * e1 * e2 * erfcx, -scale_K)

def erf_Q_positive(x, result):
    z = x * 0.7071067811865476
    zero_x = 38.48540833556734
    s = gsl_sf_result_struct()
    sq = gsl_dd()
    if x >= zero_x:
        result.val = 0.0
        result.err = 5e-324
        return 0
    if x < 1.0:
        status = gsl_sf_erfc_e(z, s)
        if status:
            return status
        result.val = 0.5 * s.val
        result.err = 0.5 * s.err + 8.881784197001252e-16 * abs(result.val)
        return 0
    sq = gsl_dd_two_prod(x, x)
    h = sq.hi
    r = sq.lo
    if x < 37.0:
        status = gsl_sf_erfcx_e(z, s)
        if status:
            return status
        result.val = 0.5 * _exp(-0.5 * h) * exp_half_residual(r) * s.val
        result.err = abs(result.val) * _fdiv(s.err, abs(s.val)) + 2.6645352591003757e-15 * abs(result.val)
        return 0
    else:
        status = gsl_sf_erfcx_e(z, s)
        if status:
            return status
        result.val = scaled_exp_half_square(h, r, s.val)
        result.err = abs(result.val) * _fdiv(s.err, abs(s.val)) + 3.552713678800501e-15 * abs(result.val)
        if result.err == 0.0 and result.val != 0.0:
            result.err = 5e-324
        return 0
from ...dd.dd import gsl_dd_two_prod
from ..._err import gsl_error
from ...sys.ldfrexp import gsl_ldexp
from ...specfunc.erf_.erfc import gsl_sf_erfc_e
from ...specfunc.erf_.erfcx import gsl_sf_erfcx_e
