"""Translated from specfunc/hyperg_0F1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _cos, _exp, _fdiv, _floor, _inf, _log, _nan, _sin, _sqrt
from .._types import gsl_sf_result_struct

def hyperg_0F1_bessel_I(nu, x, result):
    if x > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    if nu < 0.0:
        anu = -nu
        s = 0.6366197723675814 * _sin(anu * 3.141592653589793)
        ex = _exp(x)
        I = gsl_sf_result_struct()
        K = gsl_sf_result_struct()
        stat_I = gsl_sf_bessel_Inu_scaled_e(anu, x, I)
        stat_K = gsl_sf_bessel_Knu_scaled_e(anu, x, K)
        result.val = ex * I.val + s * (K.val / ex if ex else _fdiv(K.val, ex))
        result.err = ex * I.err + abs(s * K.err / ex if ex else _fdiv(s * K.err, ex))
        result.err += abs(s * (K.val / ex if ex else _fdiv(K.val, ex))) * 2.220446049250313e-16 * anu * 3.141592653589793
        return stat_K if stat_K != 0 else stat_I if stat_I != 0 else 0
    else:
        ex = _exp(x)
        I = gsl_sf_result_struct()
        stat_I = gsl_sf_bessel_Inu_scaled_e(nu, x, I)
        result.val = ex * I.val
        result.err = ex * I.err + 2.220446049250313e-16 * abs(result.val)
        return stat_I

def hyperg_0F1_bessel_J(nu, x, result):
    if nu < 0.0:
        anu = -nu
        s = _sin(anu * 3.141592653589793)
        c = _cos(anu * 3.141592653589793)
        J = gsl_sf_result_struct()
        Y = gsl_sf_result_struct()
        stat_J = gsl_sf_bessel_Jnu_e(anu, x, J)
        stat_Y = gsl_sf_bessel_Ynu_e(anu, x, Y)
        result.val = c * J.val - s * Y.val
        result.err = abs(c * J.err) + abs(s * Y.err)
        result.err += abs(anu * 3.141592653589793) * 2.220446049250313e-16 * abs(J.val + Y.val)
        return stat_Y if stat_Y != 0 else stat_J if stat_J != 0 else 0
    else:
        return gsl_sf_bessel_Jnu_e(nu, x, result)

def gsl_sf_hyperg_0F1_e(c, x, result):
    rintc = _floor(c + 0.5)
    c_neg_integer = 1 if c < 0.0 and abs(c - rintc) < 2.220446049250313e-13 else 0
    if c == 0.0 or c_neg_integer:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 0.0:
        Jcm1 = gsl_sf_result_struct()
        lg_c = gsl_sf_result_struct()
        sgn = [0.0]
        stat_g = gsl_sf_lngamma_sgn_e(c, lg_c, (sgn, 0))
        stat_J = hyperg_0F1_bessel_J(c - 1.0, 2.0 * _sqrt(-x), Jcm1)
        if stat_g != 0:
            result.val = 0.0
            result.err = 0.0
            return stat_g
        elif Jcm1.val == 0.0:
            result.val = 0.0
            result.err = 0.0
            return stat_J
        else:
            tl = _log(-x) * 0.5 * (1.0 - c)
            ln_pre_val = lg_c.val + tl
            ln_pre_err = lg_c.err + 4.440892098500626e-16 * abs(tl)
            return gsl_sf_exp_mult_err_e(ln_pre_val, ln_pre_err, sgn[0] * Jcm1.val, Jcm1.err, result)
    elif x == 0.0:
        result.val = 1.0
        result.err = 1.0
        return 0
    else:
        Icm1 = gsl_sf_result_struct()
        lg_c = gsl_sf_result_struct()
        sgn = [0.0]
        stat_g = gsl_sf_lngamma_sgn_e(c, lg_c, (sgn, 0))
        stat_I = hyperg_0F1_bessel_I(c - 1.0, 2.0 * _sqrt(x), Icm1)
        if stat_g != 0:
            result.val = 0.0
            result.err = 0.0
            return stat_g
        elif Icm1.val == 0.0:
            result.val = 0.0
            result.err = 0.0
            return stat_I
        else:
            tl = _log(x) * 0.5 * (1.0 - c)
            ln_pre_val = lg_c.val + tl
            ln_pre_err = lg_c.err + 4.440892098500626e-16 * abs(tl)
            return gsl_sf_exp_mult_err_e(ln_pre_val, ln_pre_err, sgn[0] * Icm1.val, Icm1.err, result)

def gsl_sf_hyperg_0F1(c, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_0F1_e(c, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_0F1_e(c, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_Inu import gsl_sf_bessel_Inu_scaled_e
from ..specfunc.bessel_Jnu import gsl_sf_bessel_Jnu_e
from ..specfunc.bessel_Knu import gsl_sf_bessel_Knu_scaled_e
from ..specfunc.bessel_Ynu import gsl_sf_bessel_Ynu_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_sgn_e
