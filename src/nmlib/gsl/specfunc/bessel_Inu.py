"""Translated from specfunc/bessel_Inu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _int, _nan
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_Inu_scaled_e(nu, x, result):
    if x < 0.0 or nu < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x * x < 10.0 * (nu + 1.0):
        b = gsl_sf_result_struct()
        ex = _exp(-x)
        stat = gsl_sf_bessel_IJ_taylor_e(nu, x, 1, 100, 2.220446049250313e-16, b)
        result.val = b.val * ex
        result.err = b.err * ex
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat
    elif _fdiv(0.5, nu * nu + x * x) < 6.055454452393343e-06:
        return gsl_sf_bessel_Inu_scaled_asymp_unif_e(nu, x, result)
    else:
        N = _int(nu + 0.5)
        mu = nu - N
        K_mu = [0.0]
        K_mup1 = [0.0]
        Kp_mu = [0.0]
        I_nu_ratio = [0.0]
        if x < 2.0:
            stat_Kmu = gsl_sf_bessel_K_scaled_temme(mu, x, (K_mu, 0), (K_mup1, 0), (Kp_mu, 0))
        else:
            stat_Kmu = gsl_sf_bessel_K_scaled_steed_temme_CF2(mu, x, (K_mu, 0), (K_mup1, 0), (Kp_mu, 0))
        K_nu = K_mu[0]
        K_nup1 = K_mup1[0]
        for n in range(N):
            K_num1 = K_nu
            K_nu = K_nup1
            K_nup1 = (2.0 * (mu + n + 1.0) / x if x else _fdiv(2.0 * (mu + n + 1.0), x)) * K_nu + K_num1
        stat_Irat = gsl_sf_bessel_I_CF1_ser(nu, x, (I_nu_ratio, 0))
        result.val = _fdiv(1.0, x * (K_nup1 + I_nu_ratio[0] * K_nu))
        result.err = 2.220446049250313e-16 * (0.5 * N + 2.0) * abs(result.val)
        return stat_Kmu if stat_Kmu != 0 else stat_Irat if stat_Irat != 0 else 0

def gsl_sf_bessel_Inu_e(nu, x, result):
    b = gsl_sf_result_struct()
    stat_I = gsl_sf_bessel_Inu_scaled_e(nu, x, b)
    stat_e = gsl_sf_exp_mult_err_e(x, abs(x * 2.220446049250313e-16), b.val, b.err, result)
    return stat_e if stat_e != 0 else stat_I if stat_I != 0 else 0

def gsl_sf_bessel_Inu_scaled(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Inu_scaled_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Inu_scaled_e(nu, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_Inu(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Inu_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Inu_e(nu, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_I_CF1_ser, gsl_sf_bessel_Inu_scaled_asymp_unif_e, gsl_sf_bessel_K_scaled_steed_temme_CF2
from ..specfunc.bessel_temme import gsl_sf_bessel_K_scaled_temme
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
