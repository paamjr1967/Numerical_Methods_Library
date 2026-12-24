"""Translated from specfunc/bessel_i.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _nan, _sqrt
from .._types import gsl_sf_result_struct

def bessel_il_CF1(l, x, threshold, ratio):
    kmax = 2000
    tk = 1.0
    sum = 1.0
    rhok = 0.0
    for k in range(1, kmax + 1):
        ak = _fdiv(x, 2.0 * l + 1.0 + 2.0 * k) * _fdiv(x, 2.0 * l + 3.0 + 2.0 * k)
        rhok = _fdiv(-ak * (1.0 + rhok), 1.0 + ak * (1.0 + rhok))
        tk *= rhok
        sum += tk
        if abs(tk / sum if sum else _fdiv(tk, sum)) < threshold:
            break
    else:
        k = max(1, kmax + 1)
    ratio[0][ratio[1]] = _fdiv(x, 2.0 * l + 3.0) * sum
    if k == kmax:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_bessel_i0_scaled_e(x, result):
    ax = abs(x)
    if x == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif ax < 0.2:
        eax = _exp(-ax)
        y = ax * ax
        c1 = 0.16666666666666666
        c2 = 0.008333333333333333
        c3 = 0.0001984126984126984
        c4 = 2.7557319223985893e-06
        c5 = 2.505210838544172e-08
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * c5))))
        result.val = eax * sum
        result.err = 4.440892098500626e-16 * result.val
    elif ax < 18.021826694558577:
        result.val = _fdiv(1.0 - _exp(-2.0 * ax), 2.0 * ax)
        result.err = 4.440892098500626e-16 * result.val
    else:
        result.val = _fdiv(1.0, 2.0 * ax)
        result.err = 4.440892098500626e-16 * result.val
    return 0

def gsl_sf_bessel_i1_scaled_e(x, result):
    ax = abs(x)
    if x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ax < 6.675221575521604e-308:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif ax < 0.25:
        eax = _exp(-ax)
        y = x * x
        c1 = 0.1
        c2 = 0.0035714285714285713
        c3 = 6.613756613756614e-05
        c4 = 7.515632515632515e-07
        c5 = 5.7812557812557815e-09
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * c5))))
        result.val = eax * x / 3.0 * sum
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        ex = _exp(-2.0 * ax)
        result.val = _fdiv(0.5 * (ax * (1.0 + ex) - (1.0 - ex)), ax * ax)
        result.err = 4.440892098500626e-16 * abs(result.val)
        if x < 0.0:
            result.val = -result.val
        return 0

def gsl_sf_bessel_i2_scaled_e(x, result):
    ax = abs(x)
    if x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ax < 5.966672584960166e-154:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif ax < 0.25:
        y = x * x
        c1 = 0.07142857142857142
        c2 = 0.001984126984126984
        c3 = 3.0062530062530064e-05
        c4 = 2.8906278906278904e-07
        c5 = 1.9270852604185937e-09
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * c5))))
        pre = _exp(-ax) * x * x / 15.0
        result.val = pre * sum
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        ex = _exp(-2.0 * ax)
        x2 = x * x
        result.val = _fdiv(0.5 * ((3.0 + x2) * (1.0 - ex) - 3.0 * ax * (1.0 + ex)), ax * ax * ax)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_il_scaled_e(l, x, result):
    sgn = 1.0
    ax = abs(x)
    if x < 0.0:
        sgn = -1.0 if l & 1 else 1.0
        x = -x
    if l < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 1.0 if l == 0 else 0.0
        result.err = 0.0
        return 0
    elif l == 0:
        il = gsl_sf_result_struct()
        stat_il = gsl_sf_bessel_i0_scaled_e(x, il)
        result.val = sgn * il.val
        result.err = il.err
        return stat_il
    elif l == 1:
        il = gsl_sf_result_struct()
        stat_il = gsl_sf_bessel_i1_scaled_e(x, il)
        result.val = sgn * il.val
        result.err = il.err
        return stat_il
    elif l == 2:
        il = gsl_sf_result_struct()
        stat_il = gsl_sf_bessel_i2_scaled_e(x, il)
        result.val = sgn * il.val
        result.err = il.err
        return stat_il
    elif x * x < 10.0 * (l + 1.5) / 2.718281828459045:
        b = gsl_sf_result_struct()
        stat = gsl_sf_bessel_IJ_taylor_e(l + 0.5, x, 1, 50, 2.220446049250313e-16, b)
        pre = _exp(-ax) * _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val = sgn * pre * b.val
        result.err = pre * b.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat
    elif l < 150:
        i0_scaled = gsl_sf_result_struct()
        stat_i0 = gsl_sf_bessel_i0_scaled_e(ax, i0_scaled)
        rat = [0.0]
        stat_CF1 = bessel_il_CF1(l, ax, 2.220446049250313e-16, (rat, 0))
        iellp1 = rat[0] * 1.4916681462400413e-154
        iell = 1.4916681462400413e-154
        for ell in range(l, 1 - 1, -1):
            iellm1 = iellp1 + ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * iell
            iellp1 = iell
            iell = iellm1
        result.val = sgn * i0_scaled.val * (1.4916681462400413e-154 / iell if iell else _fdiv(1.4916681462400413e-154, iell))
        result.err = i0_scaled.err * (1.4916681462400413e-154 / iell if iell else _fdiv(1.4916681462400413e-154, iell))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_i0 if stat_i0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
    elif (_fdiv(0.29, l * l + 1.0) if _fdiv(0.29, l * l + 1.0) < _fdiv(0.5, l * l + 1.0 + x * x) else _fdiv(0.5, l * l + 1.0 + x * x)) < 3.0277272261966714e-06:
        status = gsl_sf_bessel_Inu_scaled_asymp_unif_e(l + 0.5, x, result)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val *= sgn * pre
        result.err *= pre
        return status
    else:
        rt_term = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        LMAX = 489
        r_iellp1 = gsl_sf_result_struct()
        r_iell = gsl_sf_result_struct()
        stat_a1 = gsl_sf_bessel_Inu_scaled_asymp_unif_e(LMAX + 1 + 0.5, x, r_iellp1)
        stat_a2 = gsl_sf_bessel_Inu_scaled_asymp_unif_e(LMAX + 0.5, x, r_iell)
        iellp1 = r_iellp1.val
        iell = r_iell.val
        iellm1 = 0.0
        iellp1 *= rt_term
        iell *= rt_term
        for ell in range(LMAX, l + 1 - 1, -1):
            iellm1 = iellp1 + ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * iell
            iellp1 = iell
            iell = iellm1
        result.val = sgn * iellm1
        result.err = abs(result.val) * (2.220446049250313e-16 + abs(r_iellp1.err / r_iellp1.val if r_iellp1.val else _fdiv(r_iellp1.err, r_iellp1.val)) + abs(r_iell.err / r_iell.val if r_iell.val else _fdiv(r_iell.err, r_iell.val)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_a1 if stat_a1 != 0 else stat_a2 if stat_a2 != 0 else 0

def gsl_sf_bessel_il_scaled_array(lmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if x == 0.0:
        result_array_b[result_array_o] = 1.0
        for ell in range(lmax, 1 - 1, -1):
            result_array_b[result_array_o + ell] = 0.0
        return 0
    else:
        r_iellp1 = gsl_sf_result_struct()
        r_iell = gsl_sf_result_struct()
        stat_0 = gsl_sf_bessel_il_scaled_e(lmax + 1, x, r_iellp1)
        stat_1 = gsl_sf_bessel_il_scaled_e(lmax, x, r_iell)
        iellp1 = r_iellp1.val
        iell = r_iell.val
        result_array_b[result_array_o + lmax] = iell
        for ell in range(lmax, 1 - 1, -1):
            iellm1 = iellp1 + ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * iell
            iellp1 = iell
            iell = iellm1
            result_array_b[result_array_o + (ell - 1)] = iellm1
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0

def gsl_sf_bessel_i0_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_i0_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_i0_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_i1_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_i1_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_i1_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_i2_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_i2_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_i2_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_il_scaled(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_il_scaled_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_il_scaled_e(l, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_Inu_scaled_asymp_unif_e
