"""Translated from specfunc/bessel_k.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _inf, _nan, _sqrt
from .._types import gsl_sf_result_struct

def bessel_kl_scaled_small_x(l, x, result):
    num_fact = gsl_sf_result_struct()
    den = gsl_sf_pow_int(x, l + 1)
    stat_df = gsl_sf_doublefact_e(2 * l - 1 & 4294967295, num_fact)
    if stat_df != 0 or den == 0.0:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        lmax = 50
        ipos_term = gsl_sf_result_struct()
        sgn = -1.0 if l & 1 else 1.0
        ex = _exp(x)
        t = 0.5 * x * x
        sum = 1.0
        t_coeff = 1.0
        t_power = 1.0
        for i in range(1, lmax):
            t_coeff = _fdiv(t_coeff, i * (2 * (i - l) - 1))
            t_power *= t
            delta = t_power * t_coeff
            sum += delta
            if abs(delta / sum if sum else _fdiv(delta, sum)) < 2.220446049250313e-16:
                break
        stat_il = gsl_sf_bessel_il_scaled_e(l, x, ipos_term)
        ineg_term = (sgn * num_fact.val / den if den else _fdiv(sgn * num_fact.val, den)) * sum
        result.val = -sgn * 0.5 * 3.141592653589793 * (ex * ipos_term.val - ineg_term)
        result.val *= ex
        result.err = 4.440892098500626e-16 * abs(result.val)
        return stat_il

def gsl_sf_bessel_k0_scaled_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        result.val = _fdiv(3.141592653589793, 2.0 * x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_bessel_k1_scaled_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.4621487186760747e-154:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        result.val = _fdiv(3.141592653589793, 2.0 * x) * (1.0 + (1.0 / x if x else _fdiv(1.0, x)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_bessel_k2_scaled_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 3.5437097408357316e-103:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        result.val = _fdiv(3.141592653589793, 2.0 * x) * (1.0 + (3.0 / x if x else _fdiv(3.0, x)) * (1.0 + (1.0 / x if x else _fdiv(1.0, x))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0

def gsl_sf_bessel_kl_scaled_e(l, x, result):
    if l < 0 or x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif l == 0:
        return gsl_sf_bessel_k0_scaled_e(x, result)
    elif l == 1:
        return gsl_sf_bessel_k1_scaled_e(x, result)
    elif l == 2:
        return gsl_sf_bessel_k2_scaled_e(x, result)
    elif x < 3.0:
        return bessel_kl_scaled_small_x(l, x, result)
    elif 6.055454452393343e-06 * x > l * l + l + 1:
        status = gsl_sf_bessel_Knu_scaled_asympx_e(l + 0.5, x, result)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val *= pre
        result.err *= pre
        return status
    elif (_fdiv(0.29, l * l + 1.0) if _fdiv(0.29, l * l + 1.0) < _fdiv(0.5, l * l + 1.0 + x * x) else _fdiv(0.5, l * l + 1.0 + x * x)) < 6.055454452393343e-06:
        status = gsl_sf_bessel_Knu_scaled_asymp_unif_e(l + 0.5, x, result)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val *= pre
        result.err *= pre
        return status
    else:
        r_bk = gsl_sf_result_struct()
        r_bkm = gsl_sf_result_struct()
        stat_1 = gsl_sf_bessel_k1_scaled_e(x, r_bk)
        stat_0 = gsl_sf_bessel_k0_scaled_e(x, r_bkm)
        bk = r_bk.val
        bkm = r_bkm.val
        for j in range(1, l):
            bkp = ((2 * j + 1) / x if x else _fdiv(2 * j + 1, x)) * bk + bkm
            bkm = bk
            bk = bkp
        result.val = bk
        result.err = abs(bk) * (abs(r_bk.err / r_bk.val if r_bk.val else _fdiv(r_bk.err, r_bk.val)) + abs(r_bkm.err / r_bkm.val if r_bkm.val else _fdiv(r_bkm.err, r_bkm.val)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_1 if stat_1 != 0 else stat_0 if stat_0 != 0 else 0

def gsl_sf_bessel_kl_scaled_array(lmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if lmax < 0 or x <= 0.0:
        gsl_error('domain error', 1)
        return 1
    elif lmax == 0:
        result = gsl_sf_result_struct()
        stat = gsl_sf_bessel_k0_scaled_e(x, result)
        result_array_b[result_array_o] = result.val
        return stat
    else:
        r_kell = gsl_sf_result_struct()
        r_kellm1 = gsl_sf_result_struct()
        gsl_sf_bessel_k1_scaled_e(x, r_kell)
        gsl_sf_bessel_k0_scaled_e(x, r_kellm1)
        kell = r_kell.val
        kellm1 = r_kellm1.val
        result_array_b[result_array_o] = kellm1
        result_array_b[result_array_o + 1] = kell
        for ell in range(1, lmax):
            kellp1 = ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * kell + kellm1
            result_array_b[result_array_o + (ell + 1)] = kellp1
            kellm1 = kell
            kell = kellp1
        return 0

def gsl_sf_bessel_k0_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_k0_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_k0_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_k1_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_k1_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_k1_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_k2_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_k2_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_k2_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_kl_scaled(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_kl_scaled_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_kl_scaled_e(l, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_Knu_scaled_asymp_unif_e, gsl_sf_bessel_Knu_scaled_asympx_e
from ..specfunc.bessel_i import gsl_sf_bessel_il_scaled_e
from ..specfunc.gamma_.gamma import gsl_sf_doublefact_e
from ..specfunc.pow_int import gsl_sf_pow_int
