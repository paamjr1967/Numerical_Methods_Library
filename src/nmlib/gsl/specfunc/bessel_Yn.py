"""Translated from specfunc/bessel_Yn.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _log, _nan
from .._types import gsl_sf_result_struct

def bessel_Yn_small_x(n, x, result):
    y = 0.25 * x * x
    ln_x_2 = _log(0.5 * x)
    ln_nm1_fact = gsl_sf_result_struct()
    gsl_sf_lnfact_e(n - 1 & 4294967295, ln_nm1_fact)
    ln_pre1 = -n * ln_x_2 + ln_nm1_fact.val
    if ln_pre1 > 706.782712893384:
        gsl_error('error', 16)
        return 16
    sum1 = 1.0
    k_term = 1.0
    for k in range(1, n - 1 + 1):
        k_term *= _fdiv(y, k * (n - k))
        sum1 += k_term
    term1 = -_exp(ln_pre1) * sum1 / 3.141592653589793
    pre2 = -_exp(n * ln_x_2) / 3.141592653589793
    if abs(pre2) > 0.0:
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
            yk *= -y
            k_term = _fdiv(yk * (psi_kp1 + psi_npkp1 - 2.0 * ln_x_2), k_fact * npk_fact.val)
            sum2 += k_term
        term2 = pre2 * sum2
    else:
        term2 = 0.0
    result.val = term1 + term2
    result.err = 2.220446049250313e-16 * (abs(ln_pre1) * abs(term1) + abs(term2))
    result.err += 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_bessel_Yn_e(n, x, result):
    sign = 1
    if n < 0:
        n = -n
        if n & 1:
            sign = -1
    if n == 0:
        status = gsl_sf_bessel_Y0_e(x, result)
        result.val *= sign
        return status
    elif n == 1:
        status = gsl_sf_bessel_Y1_e(x, result)
        result.val *= sign
        return status
    else:
        if x <= 0.0:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        if x < 5.0:
            status = bessel_Yn_small_x(n, x, result)
            result.val *= sign
            return status
        elif 6.055454452393343e-06 * x > n * n + 1.0:
            status = gsl_sf_bessel_Ynu_asympx_e(float(n), x, result)
            result.val *= sign
            return status
        elif n > 50:
            status = gsl_sf_bessel_Ynu_asymp_Olver_e(float(n), x, result)
            result.val *= sign
            return status
        else:
            two_over_x = 2.0 / x if x else _fdiv(2.0, x)
            r_by = gsl_sf_result_struct()
            r_bym = gsl_sf_result_struct()
            stat_1 = gsl_sf_bessel_Y1_e(x, r_by)
            stat_0 = gsl_sf_bessel_Y0_e(x, r_bym)
            bym = r_bym.val
            by = r_by.val
            for j in range(1, n):
                byp = j * two_over_x * by - bym
                bym = by
                by = byp
            result.val = sign * by
            result.err = abs(result.val) * (abs(r_by.err / r_by.val if r_by.val else _fdiv(r_by.err, r_by.val)) + abs(r_bym.err / r_bym.val if r_bym.val else _fdiv(r_bym.err, r_bym.val)))
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_1 if stat_1 != 0 else stat_0 if stat_0 != 0 else 0

def gsl_sf_bessel_Yn_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if (nmin < 0 or nmax < nmin) or x <= 0.0:
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] = 0.0
        gsl_error('error', 1)
        return 1
    else:
        r_Ynm1 = gsl_sf_result_struct()
        r_Yn = gsl_sf_result_struct()
        stat_nm1 = gsl_sf_bessel_Yn_e(nmin, x, r_Ynm1)
        stat_n = gsl_sf_bessel_Yn_e(nmin + 1, x, r_Yn)
        Yn = r_Yn.val
        Ynm1 = r_Ynm1.val
        stat = stat_nm1 if stat_nm1 != 0 else stat_n if stat_n != 0 else 0
        if stat == 0:
            for n in range(nmin + 1, nmax + 1 + 1):
                result_array_b[result_array_o + (n - nmin - 1)] = Ynm1
                Ynp1 = -Ynm1 + (2.0 * n / x if x else _fdiv(2.0 * n, x)) * Yn
                Ynm1 = Yn
                Yn = Ynp1
        else:
            for n in range(nmin, nmax + 1):
                result_array_b[result_array_o + (n - nmin)] = 0.0
        return stat

def gsl_sf_bessel_Yn(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Yn_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Yn_e(n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_Y0 import gsl_sf_bessel_Y0_e
from ..specfunc.bessel_Y1 import gsl_sf_bessel_Y1_e
from ..specfunc.bessel_olver import gsl_sf_bessel_Ynu_asymp_Olver_e
from ..specfunc.bessel import gsl_sf_bessel_Ynu_asympx_e
from ..specfunc.gamma_.gamma import gsl_sf_fact_e, gsl_sf_lnfact_e
from ..specfunc.gamma_.psi import gsl_sf_psi_int_e
