"""Translated from specfunc/laguerre.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _asin, _cos, _fdiv, _inf, _log, _nan, _sin, _sqrt
from .._types import gsl_sf_result_struct

def laguerre_large_n(n, alpha, x, result):
    a = float(-n)
    b = alpha + 1.0
    eta = 2.0 * b - 4.0 * a
    cos2th = x / eta if eta else _fdiv(x, eta)
    sin2th = 1.0 - cos2th
    eps = _asin(_sqrt(cos2th))
    pre_h = 2.4674011002723395 * eta * eta * cos2th * sin2th
    lg_b = gsl_sf_result_struct()
    lnfact = gsl_sf_result_struct()
    stat_lg = gsl_sf_lngamma_e(b + n, lg_b)
    stat_lf = gsl_sf_lnfact_e(n & 4294967295, lnfact)
    pre_term1 = 0.5 * (1.0 - b) * _log(0.25 * x * eta)
    pre_term2 = 0.25 * _log(pre_h)
    lnpre_val = lg_b.val - lnfact.val + 0.5 * x + pre_term1 - pre_term2
    lnpre_err = lg_b.err + lnfact.err + 2.220446049250313e-16 * (abs(pre_term1) + abs(pre_term2))
    phi1 = 0.25 * eta * (2.0 * eps + _sin(2.0 * eps))
    ser_term1 = -_sin(phi1)
    A1 = 0.08333333333333333 * (_fdiv(5.0, 4.0 * sin2th) + (3.0 * b * b - 6.0 * b + 2.0) * sin2th - 1.0)
    ser_term2 = _fdiv(-A1 * _cos(phi1), 0.25 * eta * _sin(2.0 * eps))
    ser_val = ser_term1 + ser_term2
    ser_err = ser_term2 * ser_term2 + 2.220446049250313e-16 * (abs(ser_term1) + abs(ser_term2))
    stat_e = gsl_sf_exp_mult_err_e(lnpre_val, lnpre_err, ser_val, ser_err, result)
    result.err += 2.9802322387695312e-08 * abs(result.val)
    return stat_e if stat_e != 0 else stat_lf if stat_lf != 0 else stat_lg if stat_lg != 0 else 0

def laguerre_n_cp(n, a, x, result):
    poly_1F1_val = 1.0
    poly_1F1_err = 0.0
    if a > -1.0:
        lnbeta = gsl_sf_result_struct()
        lnnpa = _log(n + a + 1.0)
        stat_pre = gsl_sf_lnbeta_e(n + 1.0, a + 1.0, lnbeta)
        lnpre_val = -lnnpa - lnbeta.val
        lnpre_err = lnbeta.err + 2.220446049250313e-16 * abs(lnnpa) + 4.440892098500626e-16 * abs(lnpre_val)
    else:
        lnfact = gsl_sf_result_struct()
        lg1 = gsl_sf_result_struct()
        lg2 = gsl_sf_result_struct()
        s1 = [0.0]
        s2 = [0.0]
        stat_f = gsl_sf_lnfact_e(n & 4294967295, lnfact)
        stat_g1 = gsl_sf_lngamma_sgn_e(a + 1.0 + n, lg1, (s1, 0))
        stat_g2 = gsl_sf_lngamma_sgn_e(a + 1.0, lg2, (s2, 0))
        stat_pre = stat_f if stat_f != 0 else stat_g1 if stat_g1 != 0 else stat_g2 if stat_g2 != 0 else 0
        lnpre_val = lg1.val - lg2.val - lnfact.val
        lnpre_err = lg1.err + lg2.err + lnfact.err + 4.440892098500626e-16 * abs(lnpre_val)
    for k in range(n - 1, 0 - 1, -1):
        t = _fdiv(-n + k, a + 1.0 + k) * _fdiv(x, k + 1)
        r = t + (1.0 / poly_1F1_val if poly_1F1_val else _fdiv(1.0, poly_1F1_val))
        if r > (1.6179238213760842e+308 / poly_1F1_val if poly_1F1_val else _fdiv(1.6179238213760842e+308, poly_1F1_val)):
            result.val = _inf
            result.err = _inf
            return 16
        else:
            poly_1F1_val = 1.0 + t * poly_1F1_val
            poly_1F1_err += 2.220446049250313e-16 + abs(t) * poly_1F1_err
    stat_e = gsl_sf_exp_mult_err_e(lnpre_val, lnpre_err, poly_1F1_val, poly_1F1_err, result)
    return stat_e if stat_e != 0 else stat_pre if stat_pre != 0 else 0

def laguerre_n_poly_safe(n, a, x, result):
    b = a + 1.0
    mx = -x
    tc_sgn = 1.0 if x < 0.0 else -1.0 if n & 1 else 1.0
    tc = gsl_sf_result_struct()
    stat_tc = gsl_sf_taylorcoeff_e(n, abs(x), tc)
    if stat_tc == 0:
        term = tc.val * tc_sgn
        sum_val = term
        sum_err = tc.err
        for k in range(n - 1, 0 - 1, -1):
            term *= _fdiv(b + k, n - k) * (k + 1.0) / mx if mx else _fdiv(_fdiv(b + k, n - k) * (k + 1.0), mx)
            sum_val += term
            sum_err += 8.881784197001252e-16 * abs(term)
        result.val = sum_val
        result.err = sum_err + 4.440892098500626e-16 * abs(result.val)
        return 0
    elif stat_tc == 16:
        result.val = 0.0
        result.err = 0.0
        return stat_tc
    else:
        result.val = 0.0
        result.err = 0.0
        return stat_tc

def gsl_sf_laguerre_1_e(a, x, result):
    result.val = 1.0 + a - x
    result.err = 4.440892098500626e-16 * (1.0 + abs(a) + abs(x))
    return 0

def gsl_sf_laguerre_2_e(a, x, result):
    if a == -2.0:
        result.val = 0.5 * x * x
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        c0 = 0.5 * (2.0 + a) * (1.0 + a)
        c1 = -(2.0 + a)
        c2 = _fdiv(-0.5, 2.0 + a)
        result.val = c0 + c1 * x * (1.0 + c2 * x)
        result.err = 4.440892098500626e-16 * (abs(c0) + 2.0 * abs(c1 * x) * (1.0 + 2.0 * abs(c2 * x)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_laguerre_3_e(a, x, result):
    if a == -2.0:
        x2_6 = x * x / 6.0
        result.val = x2_6 * (3.0 - x)
        result.err = x2_6 * (3.0 + abs(x)) * 2.0 * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif a == -3.0:
        result.val = -x * x / 6.0
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        c0 = (3.0 + a) * (2.0 + a) * (1.0 + a) / 6.0
        c1 = _fdiv(-c0 * 3.0, 1.0 + a)
        c2 = _fdiv(-1.0, 2.0 + a)
        c3 = _fdiv(-1.0, 3.0 * (3.0 + a))
        result.val = c0 + c1 * x * (1.0 + c2 * x * (1.0 + c3 * x))
        result.err = 1.0 + 2.0 * abs(c3 * x)
        result.err = 1.0 + 2.0 * abs(c2 * x) * result.err
        result.err = 4.440892098500626e-16 * (abs(c0) + 2.0 * abs(c1 * x) * result.err)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_laguerre_n_e(n, a, x, result):
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = 1.0 + a - x
        result.err = 4.440892098500626e-16 * (1.0 + abs(a) + abs(x))
        return 0
    elif x == 0.0:
        product = a + 1.0
        for k in range(2, n + 1):
            product *= (a + k) / k if k else _fdiv(a + k, k)
        result.val = product
        result.err = 2.0 * (n + 1.0) * 2.220446049250313e-16 * abs(product) + 2.220446049250313e-16
        return 0
    elif x < 0.0 and a > -1.0:
        return laguerre_n_cp(n, a, x, result)
    elif n < 5 or (x > 0.0 and a < -n - 1):
        if laguerre_n_cp(n, a, x, result) == 0:
            return 0
        else:
            return laguerre_n_poly_safe(n, a, x, result)
    elif ((n > 10000000.0 and x > 0.0) and a > -1.0) and x < 2.0 * (a + 1.0) + 4.0 * n:
        return laguerre_large_n(n, a, x, result)
    elif a >= 0.0 or (x > 0.0 and a < -n - 1):
        lg2 = gsl_sf_result_struct()
        stat_lg2 = gsl_sf_laguerre_2_e(a, x, lg2)
        Lkm1 = 1.0 + a - x
        Lk = lg2.val
        for k in range(2, n):
            Lkp1 = _fdiv(-(k + a) * Lkm1 + (2.0 * k + a + 1.0 - x) * Lk, k + 1.0)
            Lkm1 = Lk
            Lk = Lkp1
        result.val = Lk
        result.err = (abs(lg2.err / lg2.val if lg2.val else _fdiv(lg2.err, lg2.val)) + 2.220446049250313e-16) * n * abs(Lk)
        return stat_lg2
    else:
        return laguerre_n_poly_safe(n, a, x, result)

def gsl_sf_laguerre_1(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_laguerre_1_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_laguerre_1_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_laguerre_2(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_laguerre_2_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_laguerre_2_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_laguerre_3(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_laguerre_3_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_laguerre_3_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_laguerre_n(n, a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_laguerre_n_e(n, a, x, result)
    if status != 0:
        gsl_error('gsl_sf_laguerre_n_e(n, a, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ..specfunc.gamma_.lnbeta import gsl_sf_lnbeta_e
from ..specfunc.gamma_.gamma import gsl_sf_lnfact_e, gsl_sf_taylorcoeff_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e, gsl_sf_lngamma_sgn_e
