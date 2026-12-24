"""Translated from specfunc/bessel_Jnu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman, 2017 Konrad Griessinger
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _int, _nan, _sqrt
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_Jnupos_e(nu, x, result):
    if x == 0.0:
        if nu == 0.0:
            result.val = 1.0
            result.err = 0.0
        else:
            result.val = 0.0
            result.err = 0.0
        return 0
    elif x * x < 10.0 * (nu + 1.0):
        return gsl_sf_bessel_IJ_taylor_e(nu, x, -1, 100, 2.220446049250313e-16, result)
    elif nu > 50.0:
        return gsl_sf_bessel_Jnu_asymp_Olver_e(nu, x, result)
    elif x > 1000.0:
        return gsl_sf_bessel_Jnu_asympx_e(nu, x, result)
    else:
        N = _int(nu + 0.5)
        mu = nu - N
        Jnup1_Jnu = [0.0]
        sgn_Jnu = [0.0]
        stat_CF1 = gsl_sf_bessel_J_CF1(nu, x, (Jnup1_Jnu, 0), (sgn_Jnu, 0))
        if x < 2.0:
            Y_mu = gsl_sf_result_struct()
            Y_mup1 = gsl_sf_result_struct()
            stat_mu = gsl_sf_bessel_Y_temme(mu, x, Y_mu, Y_mup1)
            Ynm1 = Y_mu.val
            Yn = Y_mup1.val
            Ynp1 = 0.0
            for n in range(1, N):
                Ynp1 = (2.0 * (mu + n) / x if x else _fdiv(2.0 * (mu + n), x)) * Yn - Ynm1
                Ynm1 = Yn
                Yn = Ynp1
            result.val = _fdiv(_fdiv(2.0, 3.141592653589793 * x), Jnup1_Jnu[0] * Yn - Ynp1)
            result.err = 2.220446049250313e-16 * (N + 2.0) * abs(result.val)
            return stat_mu if stat_mu != 0 else stat_CF1 if stat_CF1 != 0 else 0
        else:
            P = [0.0]
            Q = [0.0]
            stat_CF2 = gsl_sf_bessel_JY_steed_CF2(mu, x, (P, 0), (Q, 0))
            Jnp1 = sgn_Jnu[0] * 1.4916681462400413e-154 * Jnup1_Jnu[0]
            Jn = sgn_Jnu[0] * 1.4916681462400413e-154
            for n in range(N, 0, -1):
                Jnm1 = (2.0 * (mu + n) / x if x else _fdiv(2.0 * (mu + n), x)) * Jn - Jnp1
                Jnp1 = Jn
                Jn = Jnm1
            Jmup1_Jmu = Jnp1 / Jn if Jn else _fdiv(Jnp1, Jn)
            sgn_Jmu = float(1 if Jn >= 0.0 else -1)
            Jmuprime_Jmu = (mu / x if x else _fdiv(mu, x)) - Jmup1_Jmu
            gamma = (P[0] - Jmuprime_Jmu) / Q[0] if Q[0] else _fdiv(P[0] - Jmuprime_Jmu, Q[0])
            Jmu = sgn_Jmu * _sqrt(_fdiv(_fdiv(2.0, 3.141592653589793 * x), Q[0] + gamma * (P[0] - Jmuprime_Jmu)))
            result.val = Jmu * (sgn_Jnu[0] * 1.4916681462400413e-154) / Jn if Jn else _fdiv(Jmu * (sgn_Jnu[0] * 1.4916681462400413e-154), Jn)
            result.err = 4.440892098500626e-16 * (N + 2.0) * abs(result.val)
            return stat_CF2 if stat_CF2 != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_bessel_Jnu_e(nu, x, result):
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
        result.val = s * Yval + c * Jval
        result.err = abs(c * Yerr) + abs(s * Jerr) + abs(cerr * Yval) + abs(serr * Jval)
        return Jstatus if Jstatus != 0 else Ystatus if Ystatus != 0 else sinstatus if sinstatus != 0 else cosstatus if cosstatus != 0 else 0
    else:
        return gsl_sf_bessel_Jnupos_e(nu, x, result)

def gsl_sf_bessel_Jnu(nu, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Jnu_e(nu, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Jnu_e(nu, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_JY_steed_CF2, gsl_sf_bessel_J_CF1, gsl_sf_bessel_Jnu_asympx_e
from ..specfunc.bessel_olver import gsl_sf_bessel_Jnu_asymp_Olver_e
from ..specfunc.bessel_temme import gsl_sf_bessel_Y_temme
from ..specfunc.bessel_Ynu import gsl_sf_bessel_Ynupos_e
from ..specfunc.sincos_pi import gsl_sf_cos_pi_e, gsl_sf_sin_pi_e
