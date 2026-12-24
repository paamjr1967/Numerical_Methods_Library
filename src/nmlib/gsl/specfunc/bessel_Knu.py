"""Translated from specfunc/bessel_Knu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _floor, _int, _log, _nan, _pow
from .._types import gsl_sf_result_e10_struct, gsl_sf_result_struct

def gsl_sf_bessel_Knu_scaled_e(nu, x, result):
    if x <= 0.0 or nu < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        result_e10 = gsl_sf_result_e10_struct()
        status = gsl_sf_bessel_Knu_scaled_e10_e(nu, x, result_e10)
        status2 = gsl_sf_result_smash_e(result_e10, result)
        return status if status != 0 else status2 if status2 != 0 else 0

def gsl_sf_bessel_Knu_scaled_e10_e(nu, x, result):
    if x <= 0.0 or nu < 0.0:
        result.val = _nan
        result.err = _nan
        result.e10 = 0
        gsl_error('domain error', 1)
        return 1
    else:
        N = _int(nu + 0.5)
        mu = nu - N
        K_mu = [0.0]
        K_mup1 = [0.0]
        Kp_mu = [0.0]
        e10 = 0
        if x < 2.0:
            gsl_sf_bessel_K_scaled_temme(mu, x, (K_mu, 0), (K_mup1, 0), (Kp_mu, 0))
        else:
            gsl_sf_bessel_K_scaled_steed_temme_CF2(mu, x, (K_mu, 0), (K_mup1, 0), (Kp_mu, 0))
        K_nu = K_mu[0]
        K_nup1 = K_mup1[0]
        for n in range(N):
            K_num1 = K_nu
            K_nu = K_nup1
            if abs(K_nu) > 1.3407807929942596e+154:
                p = _floor(_log(abs(K_nu)) / 2.302585092994046)
                factor = _pow(10.0, p)
                K_num1 = K_num1 / factor if factor else _fdiv(K_num1, factor)
                K_nu = K_nu / factor if factor else _fdiv(K_nu, factor)
                e10 = _int(e10 + p)
            K_nup1 = (2.0 * (mu + n + 1.0) / x if x else _fdiv(2.0 * (mu + n + 1.0), x)) * K_nu + K_num1
        result.val = K_nu
        result.err = 4.440892098500626e-16 * (N + 4.0) * abs(result.val)
        result.e10 = e10
        return 0

def gsl_sf_bessel_Knu_e(nu, x, result):
    b = gsl_sf_result_struct()
    stat_K = gsl_sf_bessel_Knu_scaled_e(nu, x, b)
    stat_e = gsl_sf_exp_mult_err_e(-x, 0.0, b.val, b.err, result)
    return stat_e if stat_e != 0 else stat_K if stat_K != 0 else 0

def gsl_sf_bessel_lnKnu_e(nu, x, result):
    if x <= 0.0 or nu < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif nu == 0.0:
        K_scaled = gsl_sf_result_struct()
        gsl_sf_bessel_K0_scaled_e(x, K_scaled)
        result.val = -x + _log(abs(K_scaled.val))
        result.err = 2.220446049250313e-16 * abs(x) + abs(K_scaled.err / K_scaled.val if K_scaled.val else _fdiv(K_scaled.err, K_scaled.val))
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 2.0 and nu > 1.0:
        lg_nu = gsl_sf_result_struct()
        gsl_sf_lngamma_e(nu, lg_nu)
        ln_bound = -0.6931471805599453 - nu * _log(0.5 * x) + lg_nu.val
        if ln_bound > 689.782712893384:
            xi = 0.25 * x * x
            sum = 1.0 - _fdiv(xi, nu - 1.0)
            if nu > 2.0:
                sum += _fdiv(xi, nu - 1.0) * _fdiv(xi, nu - 2.0)
            result.val = ln_bound + _log(sum)
            result.err = lg_nu.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            return 0
    K_scaled_1 = gsl_sf_result_e10_struct()
    status = gsl_sf_bessel_Knu_scaled_e10_e(nu, x, K_scaled_1)
    result.val = -x + _log(abs(K_scaled_1.val)) + K_scaled_1.e10 * 2.302585092994046
    result.err = 2.220446049250313e-16 * abs(x) + abs(K_scaled_1.err / K_scaled_1.val if K_scaled_1.val else _fdiv(K_scaled_1.err, K_scaled_1.val))
    result.err += 2.220446049250313e-16 * abs(result.val)
    return status

def gsl_sf_bessel_Knu_scaled(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Knu_scaled_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Knu_scaled_e(nu, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_Knu(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Knu_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Knu_e(nu, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_lnKnu(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_lnKnu_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_lnKnu_e(nu, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_K0 import gsl_sf_bessel_K0_scaled_e
from ..specfunc.bessel import gsl_sf_bessel_K_scaled_steed_temme_CF2
from ..specfunc.bessel_temme import gsl_sf_bessel_K_scaled_temme
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.result import gsl_sf_result_smash_e
