"""Translated from specfunc/bessel_Ynu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman, 2017 Konrad Griessinger
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _int, _nan
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_Ynupos_e(nu, x, result):
    if nu > 50.0:
        return gsl_sf_bessel_Ynu_asymp_Olver_e(nu, x, result)
    else:
        N = _int(nu + 0.5)
        mu = nu - N
        Y_mu = gsl_sf_result_struct()
        Y_mup1 = gsl_sf_result_struct()
        if x < 2.0:
            stat_mu = gsl_sf_bessel_Y_temme(mu, x, Y_mu, Y_mup1)
        else:
            J_mu = gsl_sf_result_struct()
            J_mup1 = gsl_sf_result_struct()
            stat_mu = gsl_sf_bessel_JY_mu_restricted(mu, x, J_mu, J_mup1, Y_mu, Y_mup1)
        Ynm1 = Y_mu.val
        Yn = Y_mup1.val
        for n in range(1, N + 1):
            Ynp1 = (2.0 * (mu + n) / x if x else _fdiv(2.0 * (mu + n), x)) * Yn - Ynm1
            Ynm1 = Yn
            Yn = Ynp1
        result.val = Ynm1
        result.err = (N + 1.0) * abs(Ynm1) * (abs(Y_mu.err / Y_mu.val if Y_mu.val else _fdiv(Y_mu.err, Y_mu.val)) + abs(Y_mup1.err / Y_mup1.val if Y_mup1.val else _fdiv(Y_mup1.err, Y_mup1.val)))
        result.err += 4.440892098500626e-16 * abs(Ynm1)
        return stat_mu

def gsl_sf_bessel_Ynu_e(nu, x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif nu < 0.0:
        Jstatus = gsl_sf_bessel_Jnupos_e(-nu, x, result)
        Jval = result.val
        Jerr = result.err
        Ystatus = gsl_sf_bessel_Ynupos_e(-nu, x, result)
        Yval = result.val
        Yerr = result.err
        sinstatus = gsl_sf_sin_pi_e(nu, result)
        s = result.val
        serr = result.err
        cosstatus = gsl_sf_cos_pi_e(nu, result)
        c = result.val
        cerr = result.err
        result.val = c * Yval - s * Jval
        result.err = abs(c * Yerr) + abs(s * Jerr) + abs(cerr * Yval) + abs(serr * Jval)
        return Jstatus if Jstatus != 0 else Ystatus if Ystatus != 0 else sinstatus if sinstatus != 0 else cosstatus if cosstatus != 0 else 0
    else:
        return gsl_sf_bessel_Ynupos_e(nu, x, result)

def gsl_sf_bessel_Ynu(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Ynu_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Ynu_e(nu, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_JY_mu_restricted
from ..specfunc.bessel_Jnu import gsl_sf_bessel_Jnupos_e
from ..specfunc.bessel_temme import gsl_sf_bessel_Y_temme
from ..specfunc.bessel_olver import gsl_sf_bessel_Ynu_asymp_Olver_e
from ..specfunc.sincos_pi import gsl_sf_cos_pi_e, gsl_sf_sin_pi_e
