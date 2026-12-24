"""Translated from specfunc/coulomb_bound.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _nan, _sqrt
from .._types import gsl_sf_result_struct

def R_norm(n, l, Z, result):
    A = 2.0 * Z / n if n else _fdiv(2.0 * Z, n)
    pre = _sqrt(_fdiv(A * A * A, 2.0 * n))
    ln_a = gsl_sf_result_struct()
    ln_b = gsl_sf_result_struct()
    ex = gsl_sf_result_struct()
    stat_a = gsl_sf_lnfact_e(n + l & 4294967295, ln_a)
    stat_b = gsl_sf_lnfact_e(n - l - 1 & 4294967295, ln_b)
    diff_val = 0.5 * (ln_b.val - ln_a.val)
    diff_err = 0.5 * (ln_b.err + ln_a.err) + 2.220446049250313e-16 * abs(diff_val)
    stat_e = gsl_sf_exp_err_e(diff_val, diff_err, ex)
    result.val = pre * ex.val
    result.err = pre * ex.err
    result.err += 4.440892098500626e-16 * abs(result.val)
    return stat_e if stat_e != 0 else stat_a if stat_a != 0 else stat_b if stat_b != 0 else 0

def gsl_sf_hydrogenicR_1_e(Z, r, result):
    if Z > 0.0 and r >= 0.0:
        A = 2.0 * Z
        norm = A * _sqrt(Z)
        ea = _exp(-Z * r)
        result.val = norm * ea
        result.err = 4.440892098500626e-16 * abs(result.val) * abs(Z * r)
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_hydrogenicR_e(n, l, Z, r, result):
    if ((n < 1 or l > n - 1) or Z <= 0.0) or r < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        A = 2.0 * Z / n if n else _fdiv(2.0 * Z, n)
        norm = gsl_sf_result_struct()
        stat_norm = R_norm(n, l, Z, norm)
        rho = A * r
        ea = _exp(-0.5 * rho)
        pp = gsl_sf_pow_int(rho, l)
        lag = gsl_sf_result_struct()
        stat_lag = gsl_sf_laguerre_n_e(n - l - 1, float(2 * l + 1), rho, lag)
        W_val = norm.val * ea * pp
        W_err = norm.err * ea * pp
        W_err += norm.val * ((0.5 * rho + 1.0) * 2.220446049250313e-16) * ea * pp
        W_err += norm.val * ea * ((l + 1.0) * 2.220446049250313e-16) * pp
        result.val = W_val * lag.val
        result.err = W_val * lag.err + W_err * abs(lag.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        if (((l == 0 or (r > 0.0 and l > 0)) and lag.val != 0.0) and stat_lag == 0) and stat_norm == 0:
            if abs(result.val) < 2.2250738585072014e-308:
                gsl_error('underflow', 15)
                return 15
        return stat_lag if stat_lag != 0 else stat_norm if stat_norm != 0 else 0

def gsl_sf_hydrogenicR_1(Z, r):
    result = gsl_sf_result_struct()
    status = gsl_sf_hydrogenicR_1_e(Z, r, result)
    if status != 0:
        gsl_error('gsl_sf_hydrogenicR_1_e(Z, r, &result)', status)
        return result.val
    return result.val

def gsl_sf_hydrogenicR(n, l, Z, r):
    result = gsl_sf_result_struct()
    status = gsl_sf_hydrogenicR_e(n, l, Z, r, result)
    if status != 0:
        gsl_error('gsl_sf_hydrogenicR_e(n, l, Z, r, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.laguerre import gsl_sf_laguerre_n_e
from ..specfunc.gamma_.gamma import gsl_sf_lnfact_e
from ..specfunc.pow_int import gsl_sf_pow_int
