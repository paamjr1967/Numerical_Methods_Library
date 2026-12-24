"""Translated from specfunc/bessel_Kn.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _log, _nan
from .._types import gsl_sf_result_struct

def bessel_Kn_scaled_small_x(n, x, result):
    y = 0.25 * x * x
    ln_x_2 = _log(0.5 * x)
    ex = _exp(x)
    ln_nm1_fact = gsl_sf_result_struct()
    gsl_sf_lnfact_e(n - 1 & 4294967295, ln_nm1_fact)
    ln_pre1 = -n * ln_x_2 + ln_nm1_fact.val
    if ln_pre1 > 706.782712893384:
        gsl_error('error', 16)
        return 16
    sum1 = 1.0
    k_term = 1.0
    for k in range(1, n - 1 + 1):
        k_term *= _fdiv(-y, k * (n - k))
        sum1 += k_term
    term1 = 0.5 * _exp(ln_pre1) * sum1
    pre2 = 0.5 * _exp(n * ln_x_2)
    if pre2 > 0.0:
        KMAX = 20
        psi_n = gsl_sf_result_struct()
        npk_fact = gsl_sf_result_struct()
        yk = 1.0
        k_fact = 1.0
        psi_kp1 = -0.5772156649015329
        gsl_sf_psi_int_e(n, psi_n)
        gsl_sf_fact_e(n & 4294967295, npk_fact)
        psi_npkp1 = psi_n.val + (1.0 / n if n else _fdiv(1.0, n))
        sum2 = (psi_kp1 + psi_npkp1 - 2.0 * ln_x_2) / npk_fact.val if npk_fact.val else _fdiv(psi_kp1 + psi_npkp1 - 2.0 * ln_x_2, npk_fact.val)
        for k in range(1, KMAX):
            psi_kp1 += 1.0 / k if k else _fdiv(1.0, k)
            psi_npkp1 += _fdiv(1.0, n + k)
            k_fact *= k
            npk_fact.val *= n + k
            yk *= y
            k_term = _fdiv(yk * (psi_kp1 + psi_npkp1 - 2.0 * ln_x_2), k_fact * npk_fact.val)
            sum2 += k_term
        term2 = (-1.0 if n & 1 else 1.0) * pre2 * sum2
    else:
        term2 = 0.0
    result.val = ex * (term1 + term2)
    result.err = ex * 2.220446049250313e-16 * (abs(ln_pre1) * abs(term1) + abs(term2))
    result.err += 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_bessel_Kn_scaled_e(n, x, result):
    n = abs(n)
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        return gsl_sf_bessel_K0_scaled_e(x, result)
    elif n == 1:
        return gsl_sf_bessel_K1_scaled_e(x, result)
    elif x <= 5.0:
        return bessel_Kn_scaled_small_x(n, x, result)
    elif 6.055454452393343e-06 * x > 0.25 * (n * n + 1):
        return gsl_sf_bessel_Knu_scaled_asympx_e(float(n), x, result)
    elif (_fdiv(0.29, n * n) if _fdiv(0.29, n * n) < _fdiv(0.5, n * n + x * x) else _fdiv(0.5, n * n + x * x)) < 6.055454452393343e-06:
        return gsl_sf_bessel_Knu_scaled_asymp_unif_e(float(n), x, result)
    else:
        two_over_x = 2.0 / x if x else _fdiv(2.0, x)
        r_b_jm1 = gsl_sf_result_struct()
        r_b_j = gsl_sf_result_struct()
        stat_0 = gsl_sf_bessel_K0_scaled_e(x, r_b_jm1)
        stat_1 = gsl_sf_bessel_K1_scaled_e(x, r_b_j)
        b_jm1 = r_b_jm1.val
        b_j = r_b_j.val
        for j in range(1, n):
            b_jp1 = b_jm1 + j * two_over_x * b_j
            b_jm1 = b_j
            b_j = b_jp1
        result.val = b_j
        result.err = n * (abs(b_j) * (abs(r_b_jm1.err / r_b_jm1.val if r_b_jm1.val else _fdiv(r_b_jm1.err, r_b_jm1.val)) + abs(r_b_j.err / r_b_j.val if r_b_j.val else _fdiv(r_b_j.err, r_b_j.val))))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0

def gsl_sf_bessel_Kn_e(n, x, result):
    status = gsl_sf_bessel_Kn_scaled_e(n, x, result)
    ex = _exp(-x)
    result.val *= ex
    result.err *= ex
    result.err += x * 2.220446049250313e-16 * abs(result.val)
    return status

def gsl_sf_bessel_Kn_scaled_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if (nmin < 0 or nmax < nmin) or x <= 0.0:
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] = 0.0
        gsl_error('domain error', 1)
        return 1
    elif nmax == 0:
        b = gsl_sf_result_struct()
        stat = gsl_sf_bessel_K0_scaled_e(x, b)
        result_array_b[result_array_o] = b.val
        return stat
    else:
        two_over_x = 2.0 / x if x else _fdiv(2.0, x)
        r_Knm1 = gsl_sf_result_struct()
        r_Kn = gsl_sf_result_struct()
        stat_0 = gsl_sf_bessel_Kn_scaled_e(nmin, x, r_Knm1)
        stat_1 = gsl_sf_bessel_Kn_scaled_e(nmin + 1, x, r_Kn)
        stat = stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
        Kn = r_Kn.val
        Knm1 = r_Knm1.val
        for n in range(nmin + 1, nmax + 1 + 1):
            if Knm1 < 1.7976931348623157e+308:
                result_array_b[result_array_o + (n - 1 - nmin)] = Knm1
                Knp1 = Knm1 + n * two_over_x * Kn
                Knm1 = Kn
                Kn = Knp1
            else:
                for j in range(n, nmax + 1 + 1):
                    result_array_b[result_array_o + (j - 1 - nmin)] = 0.0
                gsl_error('overflow', 16)
                return 16
        return stat

def gsl_sf_bessel_Kn_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    status = gsl_sf_bessel_Kn_scaled_array(nmin, nmax, x, result_array)
    ex = _exp(-x)
    for i in range(nmax - nmin + 1):
        result_array_b[result_array_o + i] *= ex
    return status

def gsl_sf_bessel_Kn_scaled(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Kn_scaled_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Kn_scaled_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_Kn(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Kn_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Kn_e(n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_K0 import gsl_sf_bessel_K0_scaled_e
from ..specfunc.bessel_K1 import gsl_sf_bessel_K1_scaled_e
from ..specfunc.bessel import gsl_sf_bessel_Knu_scaled_asymp_unif_e, gsl_sf_bessel_Knu_scaled_asympx_e
from ..specfunc.gamma_.gamma import gsl_sf_fact_e, gsl_sf_lnfact_e
from ..specfunc.gamma_.psi import gsl_sf_psi_int_e
