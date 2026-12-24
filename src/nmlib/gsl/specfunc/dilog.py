"""Translated from specfunc/dilog.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _atan2, _cos, _fdiv, _hypot, _int, _log, _sin, _sqrt
from .._types import gsl_sf_result_struct
_series_2_kmax = 100
_dilog_series_2_c3 = 0.3333333333333333
_dilog_series_2_c4 = 0.25
_dilog_series_2_c5 = 0.2
_dilog_series_2_c6 = 0.16666666666666666
_dilog_series_2_c7 = 0.14285714285714285
_dilog_series_2_c8 = 0.125
_dilogc_unitdisk_MAGIC_SPLIT_VALUE = 0.732
_dilogc_unitdisk_zeta2 = 1.6449340668482264

def dilog_series_1(x, result):
    kmax = 1000
    sum = x
    term = x
    for k in range(2, kmax):
        rk = (k - 1.0) / k if k else _fdiv(k - 1.0, k)
        term *= x
        term *= rk * rk
        sum += term
        if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
            break
    else:
        k = max(2, kmax)
    result.val = sum
    result.err = 2.0 * abs(term)
    result.err += 4.440892098500626e-16 * abs(result.val)
    if k == kmax:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def series_2(r, result):
    rk = r
    sum = 0.5 * r
    for k in range(2, 10):
        rk *= r
        ds = _fdiv(rk, k * k * (k + 1.0))
        sum += ds
    else:
        k = max(2, 10)
    while k < _series_2_kmax:
        rk *= r
        ds = _fdiv(rk, k * k * (k + 1.0))
        sum += ds
        if abs(ds / sum if sum else _fdiv(ds, sum)) < 1.1102230246251565e-16:
            break
        k += 1
    result.val = sum
    result.err = 2.0 * _series_2_kmax * 2.220446049250313e-16 * abs(sum)
    return 0

def dilog_series_2(x, result):
    stat_s3 = series_2(x, result)
    if x > 0.01:
        t = (1.0 - x) * _log(1.0 - x) / x if x else _fdiv((1.0 - x) * _log(1.0 - x), x)
    else:
        t68 = _dilog_series_2_c6 + x * (_dilog_series_2_c7 + x * _dilog_series_2_c8)
        t38 = _dilog_series_2_c3 + x * (_dilog_series_2_c4 + x * (_dilog_series_2_c5 + x * t68))
        t = (x - 1.0) * (1.0 + x * (0.5 + x * t38))
    result.val += 1.0 + t
    result.err += 4.440892098500626e-16 * abs(t)
    return stat_s3

def dilog_xge0(x, result):
    if x > 2.0:
        ser = gsl_sf_result_struct()
        stat_ser = dilog_series_2(1.0 / x if x else _fdiv(1.0, x), ser)
        log_x = _log(x)
        t1 = 3.289868133696453
        t2 = ser.val
        t3 = 0.5 * log_x * log_x
        result.val = t1 - t2 - t3
        result.err = 2.220446049250313e-16 * abs(log_x) + ser.err
        result.err += 2.220446049250313e-16 * (abs(t1) + abs(t2) + abs(t3))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_ser
    elif x > 1.01:
        ser = gsl_sf_result_struct()
        stat_ser = dilog_series_2(1.0 - (1.0 / x if x else _fdiv(1.0, x)), ser)
        log_x = _log(x)
        log_term = log_x * (_log(1.0 - (1.0 / x if x else _fdiv(1.0, x))) + 0.5 * log_x)
        t1 = 1.6449340668482264
        t2 = ser.val
        t3 = log_term
        result.val = t1 + t2 - t3
        result.err = 2.220446049250313e-16 * abs(log_x) + ser.err
        result.err += 2.220446049250313e-16 * (abs(t1) + abs(t2) + abs(t3))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_ser
    elif x > 1.0:
        eps = x - 1.0
        lne = _log(eps)
        c0 = 1.6449340668482264
        c1 = 1.0 - lne
        c2 = -(1.0 - 2.0 * lne) / 4.0
        c3 = (1.0 - 3.0 * lne) / 9.0
        c4 = -(1.0 - 4.0 * lne) / 16.0
        c5 = (1.0 - 5.0 * lne) / 25.0
        c6 = -(1.0 - 6.0 * lne) / 36.0
        c7 = (1.0 - 7.0 * lne) / 49.0
        c8 = -(1.0 - 8.0 * lne) / 64.0
        result.val = c0 + eps * (c1 + eps * (c2 + eps * (c3 + eps * (c4 + eps * (c5 + eps * (c6 + eps * (c7 + eps * c8)))))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x == 1.0:
        result.val = 1.6449340668482264
        result.err = 7.304974700020789e-16
        return 0
    elif x > 0.5:
        ser = gsl_sf_result_struct()
        stat_ser = dilog_series_2(1.0 - x, ser)
        log_x = _log(x)
        t1 = 1.6449340668482264
        t2 = ser.val
        t3 = log_x * _log(1.0 - x)
        result.val = t1 - t2 - t3
        result.err = 2.220446049250313e-16 * abs(log_x) + ser.err
        result.err += 2.220446049250313e-16 * (abs(t1) + abs(t2) + abs(t3))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_ser
    elif x > 0.25:
        return dilog_series_2(x, result)
    elif x > 0.0:
        return dilog_series_1(x, result)
    else:
        result.val = 0.0
        result.err = 0.0
        return 0

def dilogc_series_1(r, x, y, real_result, imag_result):
    cos_theta = x / r if r else _fdiv(x, r)
    sin_theta = y / r if r else _fdiv(y, r)
    alpha = 1.0 - cos_theta
    beta = sin_theta
    ck = cos_theta
    sk = sin_theta
    rk = r
    real_sum = r * ck
    imag_sum = r * sk
    kmax = 50 + _int(_fdiv(22.0, -_log(r)))
    for k in range(2, kmax):
        ck_tmp = ck
        ck = ck - (alpha * ck + beta * sk)
        sk = sk - (alpha * sk - beta * ck_tmp)
        rk *= r
        dr = _fdiv(rk, float(k) * k) * ck
        di = _fdiv(rk, float(k) * k) * sk
        real_sum += dr
        imag_sum += di
        if abs(_fdiv(dr * dr + di * di, real_sum * real_sum + imag_sum * imag_sum)) < 4.930380657631324e-32:
            break
    real_result.val = real_sum
    real_result.err = 2.0 * kmax * 2.220446049250313e-16 * abs(real_sum)
    imag_result.val = imag_sum
    imag_result.err = 2.0 * kmax * 2.220446049250313e-16 * abs(imag_sum)
    return 0

def series_2_c(r, x, y, sum_re, sum_im):
    cos_theta = x / r if r else _fdiv(x, r)
    sin_theta = y / r if r else _fdiv(y, r)
    alpha = 1.0 - cos_theta
    beta = sin_theta
    ck = cos_theta
    sk = sin_theta
    rk = r
    real_sum = 0.5 * r * ck
    imag_sum = 0.5 * r * sk
    kmax = 30 + _int(_fdiv(18.0, -_log(r)))
    for k in range(2, kmax):
        ck_tmp = ck
        ck = ck - (alpha * ck + beta * sk)
        sk = sk - (alpha * sk - beta * ck_tmp)
        rk *= r
        dr = _fdiv(rk, float(k) * k * (k + 1.0)) * ck
        di = _fdiv(rk, float(k) * k * (k + 1.0)) * sk
        real_sum += dr
        imag_sum += di
        if abs(_fdiv(dr * dr + di * di, real_sum * real_sum + imag_sum * imag_sum)) < 4.930380657631324e-32:
            break
    sum_re.val = real_sum
    sum_re.err = 2.0 * kmax * 2.220446049250313e-16 * abs(real_sum)
    sum_im.val = imag_sum
    sum_im.err = 2.0 * kmax * 2.220446049250313e-16 * abs(imag_sum)
    return 0

def dilogc_series_2(r, x, y, real_dl, imag_dl):
    if r == 0.0:
        real_dl.val = 0.0
        imag_dl.val = 0.0
        real_dl.err = 0.0
        imag_dl.err = 0.0
        return 0
    else:
        sum_re = gsl_sf_result_struct()
        sum_im = gsl_sf_result_struct()
        stat_s3 = series_2_c(r, x, y, sum_re, sum_im)
        ln_omz_r = gsl_sf_result_struct()
        ln_omz_theta = gsl_sf_result_struct()
        stat_log = gsl_sf_complex_log_e(1.0 - x, -y, ln_omz_r, ln_omz_theta)
        t_x = _fdiv(ln_omz_r.val * x + ln_omz_theta.val * y, r * r)
        t_y = _fdiv(-ln_omz_r.val * y + ln_omz_theta.val * x, r * r)
        r_x = (1.0 - x) * t_x + y * t_y
        r_y = (1.0 - x) * t_y - y * t_x
        real_dl.val = sum_re.val + r_x + 1.0
        imag_dl.val = sum_im.val + r_y
        real_dl.err = sum_re.err + 4.440892098500626e-16 * (abs(real_dl.val) + abs(r_x))
        imag_dl.err = sum_im.err + 4.440892098500626e-16 * (abs(imag_dl.val) + abs(r_y))
        return stat_s3 if stat_s3 != 0 else stat_log if stat_log != 0 else 0

def dilogc_series_3(r, x, y, real_result, imag_result):
    theta = _atan2(y, x)
    cos_theta = x / r if r else _fdiv(x, r)
    sin_theta = y / r if r else _fdiv(y, r)
    a = _log(r)
    omc = 1.0 - cos_theta
    omc2 = omc * omc
    H_re = [0.0] * 7
    H_im = [0.0] * 7
    Him0 = gsl_sf_result_struct()
    H_re[0] = 1.6449340668482264 + 0.25 * (theta * theta - 6.283185307179586 * abs(theta))
    gsl_sf_clausen_e(theta, Him0)
    H_im[0] = Him0.val
    H_re[1] = -0.5 * _log(2.0 * omc)
    H_im[1] = -_atan2(-sin_theta, omc)
    H_re[2] = -0.5
    H_im[2] = 0.5 * sin_theta / omc if omc else _fdiv(0.5 * sin_theta, omc)
    H_re[3] = -0.5 / omc if omc else _fdiv(-0.5, omc)
    H_im[3] = 0.0
    H_re[4] = 0.0
    H_im[4] = -0.5 * sin_theta / omc2 if omc2 else _fdiv(-0.5 * sin_theta, omc2)
    H_re[5] = 0.5 * (2.0 + cos_theta) / omc2 if omc2 else _fdiv(0.5 * (2.0 + cos_theta), omc2)
    H_im[5] = 0.0
    H_re[6] = 0.0
    H_im[6] = _fdiv(0.5 * sin_theta, omc2 * omc2 * omc) * (8.0 * omc - sin_theta * sin_theta * (3.0 + cos_theta))
    sum_re = H_re[0]
    sum_im = H_im[0]
    an = 1.0
    nfact = 1.0
    for n in range(1, 6 + 1):
        an *= a
        nfact *= n
        t = an / nfact if nfact else _fdiv(an, nfact)
        sum_re += t * H_re[n]
        sum_im += t * H_im[n]
    real_result.val = sum_re
    real_result.err = 2.6645352591003757e-15 * abs(sum_re) + abs(an / nfact if nfact else _fdiv(an, nfact))
    imag_result.val = sum_im
    imag_result.err = 2.6645352591003757e-15 * abs(sum_im) + Him0.err + abs(an / nfact if nfact else _fdiv(an, nfact))
    return 0

def dilogc_fundamental(r, x, y, real_dl, imag_dl):
    if r > 0.98:
        return dilogc_series_3(r, x, y, real_dl, imag_dl)
    elif r > 0.25:
        return dilogc_series_2(r, x, y, real_dl, imag_dl)
    else:
        return dilogc_series_1(r, x, y, real_dl, imag_dl)

def dilogc_unitdisk(x, y, real_dl, imag_dl):
    r = _hypot(x, y)
    if x > _dilogc_unitdisk_MAGIC_SPLIT_VALUE:
        x_tmp = 1.0 - x
        y_tmp = -y
        r_tmp = _hypot(x_tmp, y_tmp)
        result_re_tmp = gsl_sf_result_struct()
        result_im_tmp = gsl_sf_result_struct()
        stat_dilog = dilogc_fundamental(r_tmp, x_tmp, y_tmp, result_re_tmp, result_im_tmp)
        lnz = _log(r)
        lnomz = _log(r_tmp)
        argz = _atan2(y, x)
        argomz = _atan2(y_tmp, x_tmp)
        real_dl.val = -result_re_tmp.val + _dilogc_unitdisk_zeta2 - lnz * lnomz + argz * argomz
        real_dl.err = result_re_tmp.err
        real_dl.err += 4.440892098500626e-16 * (_dilogc_unitdisk_zeta2 + abs(lnz * lnomz) + abs(argz * argomz))
        imag_dl.val = -result_im_tmp.val - argz * lnomz - argomz * lnz
        imag_dl.err = result_im_tmp.err
        imag_dl.err += 4.440892098500626e-16 * (abs(argz * lnomz) + abs(argomz * lnz))
        return stat_dilog
    else:
        return dilogc_fundamental(r, x, y, real_dl, imag_dl)

def gsl_sf_dilog_e(x, result):
    if x >= 0.0:
        return dilog_xge0(x, result)
    else:
        d1 = gsl_sf_result_struct()
        d2 = gsl_sf_result_struct()
        stat_d1 = dilog_xge0(-x, d1)
        stat_d2 = dilog_xge0(x * x, d2)
        result.val = -d1.val + 0.5 * d2.val
        result.err = d1.err + 0.5 * d2.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_d1 if stat_d1 != 0 else stat_d2 if stat_d2 != 0 else 0

def gsl_sf_complex_dilog_xy_e(x, y, real_dl, imag_dl):
    zeta2 = 1.6449340668482264
    r2 = x * x + y * y
    if y == 0.0:
        if x >= 1.0:
            imag_dl.val = -3.141592653589793 * _log(x)
            imag_dl.err = 4.440892098500626e-16 * abs(imag_dl.val)
        else:
            imag_dl.val = 0.0
            imag_dl.err = 0.0
        return gsl_sf_dilog_e(x, real_dl)
    elif abs(r2 - 1.0) < 2.220446049250313e-16:
        theta = _atan2(y, x)
        term1 = theta * theta / 4.0
        term2 = 3.141592653589793 * abs(theta) / 2.0
        real_dl.val = zeta2 + term1 - term2
        real_dl.err = 4.440892098500626e-16 * (zeta2 + term1 + term2)
        return gsl_sf_clausen_e(theta, imag_dl)
    elif r2 < 1.0:
        return dilogc_unitdisk(x, y, real_dl, imag_dl)
    else:
        r = _sqrt(r2)
        x_tmp = x / r2 if r2 else _fdiv(x, r2)
        y_tmp = -y / r2 if r2 else _fdiv(-y, r2)
        result_re_tmp = gsl_sf_result_struct()
        result_im_tmp = gsl_sf_result_struct()
        stat_dilog = dilogc_unitdisk(x_tmp, y_tmp, result_re_tmp, result_im_tmp)
        theta = _atan2(y, x)
        theta_abs = abs(theta)
        theta_sgn = -1.0 if theta < 0.0 else 1.0
        ln_minusz_re = _log(r)
        ln_minusz_im = theta_sgn * (theta_abs - 3.141592653589793)
        lmz2_re = ln_minusz_re * ln_minusz_re - ln_minusz_im * ln_minusz_im
        lmz2_im = 2.0 * ln_minusz_re * ln_minusz_im
        real_dl.val = -result_re_tmp.val - 0.5 * lmz2_re - zeta2
        real_dl.err = result_re_tmp.err + 4.440892098500626e-16 * (0.5 * abs(lmz2_re) + zeta2)
        imag_dl.val = -result_im_tmp.val - 0.5 * lmz2_im
        imag_dl.err = result_im_tmp.err + 4.440892098500626e-16 * abs(lmz2_im)
        return stat_dilog

def gsl_sf_complex_dilog_e(r, theta, real_dl, imag_dl):
    cos_theta = _cos(theta)
    sin_theta = _sin(theta)
    x = r * cos_theta
    y = r * sin_theta
    return gsl_sf_complex_dilog_xy_e(x, y, real_dl, imag_dl)

def gsl_sf_complex_spence_xy_e(x, y, real_sp, imag_sp):
    oms_x = 1.0 - x
    oms_y = -y
    return gsl_sf_complex_dilog_xy_e(oms_x, oms_y, real_sp, imag_sp)

def gsl_sf_dilog(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_dilog_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_dilog_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.clausen import gsl_sf_clausen_e
from ..specfunc.log import gsl_sf_complex_log_e
