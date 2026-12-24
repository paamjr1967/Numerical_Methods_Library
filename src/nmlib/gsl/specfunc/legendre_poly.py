"""Translated from specfunc/legendre_poly.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2002 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _acos, _exp, _fdiv, _inf, _log, _nan, _sinh, _sqrt
from .._types import gsl_sf_result_struct

def legendre_Pmm(m, x):
    if m == 0:
        return 1.0
    else:
        p_mm = 1.0
        root_factor = _sqrt(1.0 - x) * _sqrt(1.0 + x)
        fact_coeff = 1.0
        for i in range(1, m + 1):
            p_mm *= -fact_coeff * root_factor
            fact_coeff += 2.0
        return p_mm

def gsl_sf_legendre_P1_e(x, result):
    result.val = x
    result.err = 0.0
    return 0

def gsl_sf_legendre_P2_e(x, result):
    result.val = 0.5 * (3.0 * x * x - 1.0)
    result.err = 2.220446049250313e-16 * (abs(3.0 * x * x) + 1.0)
    return 0

def gsl_sf_legendre_P3_e(x, result):
    result.val = 0.5 * x * (5.0 * x * x - 3.0)
    result.err = 2.220446049250313e-16 * (abs(result.val) + 0.5 * abs(x) * (abs(5.0 * x * x) + 3.0))
    return 0

def gsl_sf_legendre_Pl_e(l, x, result):
    if (l < 0 or x < -1.0) or x > 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif l == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif l == 1:
        result.val = x
        result.err = 0.0
        return 0
    elif l == 2:
        result.val = 0.5 * (3.0 * x * x - 1.0)
        result.err = 2.220446049250313e-16 * (abs(3.0 * x * x) + 1.0)
        return 0
    elif x == 1.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif x == -1.0:
        result.val = -1.0 if l & 1 else 1.0
        result.err = 0.0
        return 0
    elif l < 100000:
        p_ellm2 = 1.0
        p_ellm1 = x
        p_ell = p_ellm1
        e_ellm2 = 2.220446049250313e-16
        e_ellm1 = abs(x) * 2.220446049250313e-16
        e_ell = e_ellm1
        for ell in range(2, l + 1):
            p_ell = (x * (2 * ell - 1) * p_ellm1 - (ell - 1) * p_ellm2) / ell if ell else _fdiv(x * (2 * ell - 1) * p_ellm1 - (ell - 1) * p_ellm2, ell)
            p_ellm2 = p_ellm1
            p_ellm1 = p_ell
            e_ell = 0.5 * (abs(x) * (2 * ell - 1.0) * e_ellm1 + (ell - 1.0) * e_ellm2) / ell if ell else _fdiv(0.5 * (abs(x) * (2 * ell - 1.0) * e_ellm1 + (ell - 1.0) * e_ellm2), ell)
            e_ellm2 = e_ellm1
            e_ellm1 = e_ell
        result.val = p_ell
        result.err = e_ell + l * abs(p_ell) * 2.220446049250313e-16
        return 0
    else:
        u = l + 0.5
        th = _acos(x)
        J0 = gsl_sf_result_struct()
        Jm1 = gsl_sf_result_struct()
        stat_J0 = gsl_sf_bessel_J0_e(u * th, J0)
        stat_Jm1 = gsl_sf_bessel_Jn_e(-1, u * th, Jm1)
        if th < 0.0001220703125:
            B00 = (1.0 + th * th / 15.0) / 24.0
            pre = 1.0 + th * th / 12.0
        else:
            sin_th = _sqrt(1.0 - x * x)
            cot_th = x / sin_th if sin_th else _fdiv(x, sin_th)
            B00 = _fdiv(0.125 * (1.0 - th * cot_th), th * th)
            pre = _sqrt(th / sin_th if sin_th else _fdiv(th, sin_th))
        c1 = (th / u if u else _fdiv(th, u)) * B00
        result.val = pre * (J0.val + c1 * Jm1.val)
        result.err = pre * (J0.err + abs(c1) * Jm1.err)
        result.err += 1.4901161193847656e-08 * abs(result.val)
        return stat_J0 if stat_J0 != 0 else stat_Jm1 if stat_Jm1 != 0 else 0

def gsl_sf_legendre_Pl_array(lmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if (lmax < 0 or x < -1.0) or x > 1.0:
        gsl_error('domain error', 1)
        return 1
    elif lmax == 0:
        result_array_b[result_array_o] = 1.0
        return 0
    elif lmax == 1:
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = x
        return 0
    else:
        p_ellm2 = 1.0
        p_ellm1 = x
        p_ell = p_ellm1
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = x
        for ell in range(2, lmax + 1):
            p_ell = (x * (2 * ell - 1) * p_ellm1 - (ell - 1) * p_ellm2) / ell if ell else _fdiv(x * (2 * ell - 1) * p_ellm1 - (ell - 1) * p_ellm2, ell)
            p_ellm2 = p_ellm1
            p_ellm1 = p_ell
            result_array_b[result_array_o + ell] = p_ell
        return 0

def gsl_sf_legendre_Pl_deriv_array(lmax, x, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    stat_array = gsl_sf_legendre_Pl_array(lmax, x, result_array)
    if lmax >= 0:
        result_deriv_array_b[result_deriv_array_o] = 0.0
    if lmax >= 1:
        result_deriv_array_b[result_deriv_array_o + 1] = 1.0
    if stat_array == 0:
        if abs(x - 1.0) * (lmax + 1.0) * (lmax + 1.0) < 1.4901161193847656e-08:
            for ell in range(2, lmax + 1):
                pre = 0.5 * ell * (ell + 1.0)
                result_deriv_array_b[result_deriv_array_o + ell] = pre * (1.0 - 0.25 * (1.0 - x) * (ell + 2.0) * (ell - 1.0))
        elif abs(x + 1.0) * (lmax + 1.0) * (lmax + 1.0) < 1.4901161193847656e-08:
            for ell in range(2, lmax + 1):
                sgn = 1.0 if ell & 1 else -1.0
                pre = sgn * 0.5 * ell * (ell + 1.0)
                result_deriv_array_b[result_deriv_array_o + ell] = pre * (1.0 - 0.25 * (1.0 + x) * (ell + 2.0) * (ell - 1.0))
        else:
            diff_a = 1.0 + x
            diff_b = 1.0 - x
            for ell in range(2, lmax + 1):
                result_deriv_array_b[result_deriv_array_o + ell] = _fdiv(-ell * (x * result_array_b[result_array_o + ell] - result_array_b[result_array_o + (ell - 1)]), diff_a * diff_b)
        return 0
    else:
        return stat_array

def gsl_sf_legendre_Plm_e(l, m, x, result):
    dif = float(l - m)
    sum = float(l + m)
    t_d = 0.0 if dif == 0.0 else 0.5 * dif * (_log(dif) - 1.0)
    t_s = 0.0 if dif == 0.0 else 0.5 * sum * (_log(sum) - 1.0)
    exp_check = 0.5 * _log(2.0 * l + 1.0) + t_d - t_s
    if ((m < 0 or l < m) or x < -1.0) or x > 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif exp_check < -698.3964185322641:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        err_amp = _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - abs(x)))
        p_mm = legendre_Pmm(m, x)
        p_mmp1 = x * (2 * m + 1) * p_mm
        if l == m:
            result.val = p_mm
            result.err = err_amp * 2.0 * 2.220446049250313e-16 * abs(p_mm)
            return 0
        elif l == m + 1:
            result.val = p_mmp1
            result.err = err_amp * 2.0 * 2.220446049250313e-16 * abs(p_mmp1)
            return 0
        else:
            p_ellm2 = p_mm
            p_ellm1 = p_mmp1
            p_ell = 0.0
            for ell in range(m + 2, l + 1):
                p_ell = _fdiv(x * (2 * ell - 1) * p_ellm1 - (ell + m - 1) * p_ellm2, ell - m)
                p_ellm2 = p_ellm1
                p_ellm1 = p_ell
            result.val = p_ell
            result.err = err_amp * (0.5 * (l - m) + 1.0) * 2.220446049250313e-16 * abs(p_ell)
            return 0

def gsl_sf_legendre_sphPlm_e(l, m, x, result):
    if ((m < 0 or l < m) or x < -1.0) or x > 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif m == 0:
        P = gsl_sf_result_struct()
        stat_P = gsl_sf_legendre_Pl_e(l, x, P)
        pre = _sqrt((2.0 * l + 1.0) / 12.566370614359172)
        result.val = pre * P.val
        result.err = pre * P.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_P
    elif x == 1.0 or x == -1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        lncirc = gsl_sf_result_struct()
        lnpoch = gsl_sf_result_struct()
        ex_pre = gsl_sf_result_struct()
        sgn = -1.0 if m & 1 else 1.0
        y_mmp1_factor = x * _sqrt(2.0 * m + 3.0)
        gsl_sf_log1p_e(-x * x, lncirc)
        gsl_sf_lnpoch_e(float(m), 0.5, lnpoch)
        lnpre_val = -0.28618247146235004 + 0.5 * (lnpoch.val + m * lncirc.val)
        lnpre_err = 6.354527381232656e-17 + 0.5 * (lnpoch.err + abs(m) * lncirc.err)
        ex_pre.val = _exp(lnpre_val)
        ex_pre.err = 2.0 * (_sinh(lnpre_err) + 2.220446049250313e-16) * ex_pre.val
        sr = _sqrt((2.0 + (1.0 / m if m else _fdiv(1.0, m))) / 12.566370614359172)
        y_mm = sgn * sr * ex_pre.val
        y_mm_err = 4.440892098500626e-16 * abs(y_mm) + sr * ex_pre.err
        y_mm_err *= 1.0 + _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - x))
        y_mmp1 = y_mmp1_factor * y_mm
        y_mmp1_err = abs(y_mmp1_factor) * y_mm_err
        if l == m:
            result.val = y_mm
            result.err = y_mm_err
            result.err += 4.440892098500626e-16 * abs(y_mm)
            return 0
        elif l == m + 1:
            result.val = y_mmp1
            result.err = y_mmp1_err
            result.err += 4.440892098500626e-16 * abs(y_mmp1)
            return 0
        else:
            y_ell = 0.0
            y_ell_err = 0.0
            for ell in range(m + 2, l + 1):
                rat1 = _fdiv(float(ell - m), float(ell + m))
                rat2 = _fdiv(ell - m - 1.0, ell + m - 1.0)
                factor1 = _sqrt(rat1 * (2.0 * ell + 1.0) * (2.0 * ell - 1.0))
                factor2 = _sqrt(_fdiv(rat1 * rat2 * (2.0 * ell + 1.0), 2.0 * ell - 3.0))
                y_ell = _fdiv(x * y_mmp1 * factor1 - (ell + m - 1.0) * y_mm * factor2, ell - m)
                y_mm = y_mmp1
                y_mmp1 = y_ell
                y_ell_err = _fdiv(0.5 * (abs(x * factor1) * y_mmp1_err + abs((ell + m - 1.0) * factor2) * y_mm_err), abs(ell - m))
                y_mm_err = y_mmp1_err
                y_mmp1_err = y_ell_err
            result.val = y_ell
            result.err = y_ell_err + (0.5 * (l - m) + 1.0) * 2.220446049250313e-16 * abs(y_ell)
            return 0

def gsl_sf_legendre_Plm_array(lmax, m, x, result_array):
    result_array_b, result_array_o = result_array or _N
    dif = float(lmax - m)
    sum = float(lmax + m)
    t_d = 0.0 if dif == 0.0 else 0.5 * dif * (_log(dif) - 1.0)
    t_s = 0.0 if dif == 0.0 else 0.5 * sum * (_log(sum) - 1.0)
    exp_check = 0.5 * _log(2.0 * lmax + 1.0) + t_d - t_s
    if ((m < 0 or lmax < m) or x < -1.0) or x > 1.0:
        gsl_error('domain error', 1)
        return 1
    elif m > 0 and (x == 1.0 or x == -1.0):
        for ell in range(m, lmax + 1):
            result_array_b[result_array_o + (ell - m)] = 0.0
        return 0
    elif exp_check < -698.3964185322641:
        gsl_error('overflow', 16)
        return 16
    else:
        p_mm = legendre_Pmm(m, x)
        p_mmp1 = x * (2.0 * m + 1.0) * p_mm
        if lmax == m:
            result_array_b[result_array_o] = p_mm
            return 0
        elif lmax == m + 1:
            result_array_b[result_array_o] = p_mm
            result_array_b[result_array_o + 1] = p_mmp1
            return 0
        else:
            p_ellm2 = p_mm
            p_ellm1 = p_mmp1
            p_ell = 0.0
            result_array_b[result_array_o] = p_mm
            result_array_b[result_array_o + 1] = p_mmp1
            for ell in range(m + 2, lmax + 1):
                p_ell = _fdiv(x * (2.0 * ell - 1.0) * p_ellm1 - (ell + m - 1) * p_ellm2, ell - m)
                p_ellm2 = p_ellm1
                p_ellm1 = p_ell
                result_array_b[result_array_o + (ell - m)] = p_ell
            return 0

def gsl_sf_legendre_Plm_deriv_array(lmax, m, x, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if m < 0 or m > lmax:
        gsl_error('m < 0 or m > lmax', 1)
        return 1
    elif m == 0:
        return gsl_sf_legendre_Pl_deriv_array(lmax, x, result_array, result_deriv_array)
    else:
        stat_array = gsl_sf_legendre_Plm_array(lmax, m, x, result_array)
        if stat_array == 0:
            if m == 1 and 1.0 - abs(x) < 2.220446049250313e-16:
                gsl_error('divergence near |x| = 1.0 since m = 1', 16)
                return 16
            elif m == 2 and 1.0 - abs(x) < 2.220446049250313e-16:
                if abs(x - 1.0) < 2.220446049250313e-16:
                    for ell in range(m, lmax + 1):
                        result_deriv_array_b[result_deriv_array_o + (ell - m)] = -0.25 * x * (ell - 1.0) * ell * (ell + 1.0) * (ell + 2.0)
                elif abs(x + 1.0) < 2.220446049250313e-16:
                    for ell in range(m, lmax + 1):
                        sgn = 1.0 if ell & 1 else -1.0
                        result_deriv_array_b[result_deriv_array_o + (ell - m)] = -0.25 * sgn * x * (ell - 1.0) * ell * (ell + 1.0) * (ell + 2.0)
                return 0
            elif 1.0 - abs(x) < 2.220446049250313e-16:
                for ell in range(m, lmax + 1):
                    result_deriv_array_b[result_deriv_array_o + (ell - m)] = 0.0
                return 0
            else:
                diff_a = 1.0 + x
                diff_b = 1.0 - x
                result_deriv_array_b[result_deriv_array_o] = _fdiv(-m * x, diff_a * diff_b) * result_array_b[result_array_o]
                if lmax - m >= 1:
                    result_deriv_array_b[result_deriv_array_o + 1] = (2.0 * m + 1.0) * (x * result_deriv_array_b[result_deriv_array_o] + result_array_b[result_array_o])
                for ell in range(m + 2, lmax + 1):
                    result_deriv_array_b[result_deriv_array_o + (ell - m)] = _fdiv(-(ell * x * result_array_b[result_array_o + (ell - m)] - (ell + m) * result_array_b[result_array_o + (ell - 1 - m)]), diff_a * diff_b)
                return 0
        else:
            return stat_array

def gsl_sf_legendre_sphPlm_array(lmax, m, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if ((m < 0 or lmax < m) or x < -1.0) or x > 1.0:
        gsl_error('error', 1)
        return 1
    elif m > 0 and (x == 1.0 or x == -1.0):
        for ell in range(m, lmax + 1):
            result_array_b[result_array_o + (ell - m)] = 0.0
        return 0
    else:
        if m == 0:
            y_mm = 0.28209479177387814
            y_mmp1 = x * 1.7320508075688772 * y_mm
        else:
            lncirc = gsl_sf_result_struct()
            lnpoch = gsl_sf_result_struct()
            sgn = -1.0 if m & 1 else 1.0
            gsl_sf_log1p_e(-x * x, lncirc)
            gsl_sf_lnpoch_e(float(m), 0.5, lnpoch)
            lnpre = -0.28618247146235004 + 0.5 * (lnpoch.val + m * lncirc.val)
            y_mm = _sqrt((2.0 + (1.0 / m if m else _fdiv(1.0, m))) / 12.566370614359172) * sgn * _exp(lnpre)
            y_mmp1 = x * _sqrt(2.0 * m + 3.0) * y_mm
        if lmax == m:
            result_array_b[result_array_o] = y_mm
            return 0
        elif lmax == m + 1:
            result_array_b[result_array_o] = y_mm
            result_array_b[result_array_o + 1] = y_mmp1
            return 0
        else:
            result_array_b[result_array_o] = y_mm
            result_array_b[result_array_o + 1] = y_mmp1
            for ell in range(m + 2, lmax + 1):
                rat1 = _fdiv(float(ell - m), float(ell + m))
                rat2 = _fdiv(ell - m - 1.0, ell + m - 1.0)
                factor1 = _sqrt(rat1 * (2 * ell + 1) * (2 * ell - 1))
                factor2 = _sqrt(_fdiv(rat1 * rat2 * (2 * ell + 1), 2 * ell - 3))
                y_ell = _fdiv(x * y_mmp1 * factor1 - (ell + m - 1) * y_mm * factor2, ell - m)
                y_mm = y_mmp1
                y_mmp1 = y_ell
                result_array_b[result_array_o + (ell - m)] = y_ell
        return 0

def gsl_sf_legendre_sphPlm_deriv_array(lmax, m, x, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if ((m < 0 or lmax < m) or x < -1.0) or x > 1.0:
        gsl_error('domain', 1)
        return 1
    elif m == 0:
        stat_array = gsl_sf_legendre_Pl_deriv_array(lmax, x, result_array, result_deriv_array)
        for ell in range(lmax + 1):
            prefactor = _sqrt((2.0 * ell + 1.0) / 12.566370614359172)
            result_array_b[result_array_o + ell] *= prefactor
            result_deriv_array_b[result_deriv_array_o + ell] *= prefactor
        return stat_array
    elif m == 1:
        stat_array = gsl_sf_legendre_Plm_deriv_array(lmax, m, x, result_array, result_deriv_array)
        for ell in range(1, lmax + 1):
            prefactor = _sqrt(_fdiv(_fdiv(2.0 * ell + 1.0, ell + 1.0), 12.566370614359172 * ell))
            result_array_b[result_array_o + (ell - 1)] *= prefactor
            result_deriv_array_b[result_deriv_array_o + (ell - 1)] *= prefactor
        return stat_array
    else:
        stat_array = gsl_sf_legendre_sphPlm_array(lmax, m, x, result_array)
        if stat_array == 0:
            if 1.0 - abs(x) < 2.220446049250313e-16:
                for ell in range(m, lmax + 1):
                    result_deriv_array_b[result_deriv_array_o + (ell - m)] = 0.0
                return 0
            else:
                diff_a = 1.0 + x
                diff_b = 1.0 - x
                result_deriv_array_b[result_deriv_array_o] = _fdiv(-m * x, diff_a * diff_b) * result_array_b[result_array_o]
                if lmax - m >= 1:
                    result_deriv_array_b[result_deriv_array_o + 1] = _sqrt(2.0 * m + 3.0) * (x * result_deriv_array_b[result_deriv_array_o] + result_array_b[result_array_o])
                for ell in range(m + 2, lmax + 1):
                    c1 = _sqrt(_fdiv(2.0 * ell + 1.0, 2.0 * ell - 1.0) * _fdiv(float(ell - m), float(ell + m)))
                    result_deriv_array_b[result_deriv_array_o + (ell - m)] = _fdiv(-(ell * x * result_array_b[result_array_o + (ell - m)] - c1 * (ell + m) * result_array_b[result_array_o + (ell - 1 - m)]), diff_a * diff_b)
                return 0
        else:
            return stat_array

def gsl_sf_legendre_array_size(lmax, m):
    return lmax - m + 1

def gsl_sf_legendre_P1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_P1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_P1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_P2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_P2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_P2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_P3(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_P3_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_P3_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_Pl(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_Pl_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_Pl_e(l, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_Plm(l, m, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_Plm_e(l, m, x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_Plm_e(l, m, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_sphPlm(l, m, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_sphPlm_e(l, m, x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_sphPlm_e(l, m, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_J0 import gsl_sf_bessel_J0_e
from ..specfunc.bessel_Jn import gsl_sf_bessel_Jn_e
from ..specfunc.poch import gsl_sf_lnpoch_e
from ..specfunc.log_.log1p import gsl_sf_log1p_e
