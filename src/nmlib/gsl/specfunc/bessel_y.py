"""Translated from specfunc/bessel_y.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _inf, _nan, _sqrt
from .._types import gsl_sf_result_struct

def bessel_yl_small_x(l, x, result):
    num_fact = gsl_sf_result_struct()
    den = gsl_sf_pow_int(x, l + 1)
    stat_df = gsl_sf_doublefact_e(2 * l - 1 & 4294967295, num_fact)
    if stat_df != 0 or den == 0.0:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        lmax = 200
        t = -0.5 * x * x
        sum = 1.0
        t_coeff = 1.0
        t_power = 1.0
        for i in range(1, lmax + 1):
            t_coeff = _fdiv(t_coeff, i * (2 * (i - l) - 1))
            t_power *= t
            delta = t_power * t_coeff
            sum += delta
            if abs(delta / sum if sum else _fdiv(delta, sum)) < 1.1102230246251565e-16:
                break
        result.val = (-num_fact.val / den if den else _fdiv(-num_fact.val, den)) * sum
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_y0_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif True and x < 5.562684646268003e-309:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        cos_result = gsl_sf_result_struct()
        stat = gsl_sf_cos_e(x, cos_result)
        result.val = -cos_result.val / x if x else _fdiv(-cos_result.val, x)
        result.err = abs(cos_result.err / x if x else _fdiv(cos_result.err, x))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat

def gsl_sf_bessel_y1_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 7.458340731200208e-155:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < 0.25:
        y = x * x
        c1 = 0.5
        c2 = -0.125
        c3 = 0.006944444444444444
        c4 = -0.00017361111111111112
        c5 = 2.48015873015873e-06
        c6 = -2.296443268665491e-08
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * c6)))))
        result.val = -sum / y if y else _fdiv(-sum, y)
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        cos_result = gsl_sf_result_struct()
        sin_result = gsl_sf_result_struct()
        stat_cos = gsl_sf_cos_e(x, cos_result)
        stat_sin = gsl_sf_sin_e(x, sin_result)
        cx = cos_result.val
        sx = sin_result.val
        result.val = -((cx / x if x else _fdiv(cx, x)) + sx) / x if x else _fdiv(-((cx / x if x else _fdiv(cx, x)) + sx), x)
        result.err = _fdiv(abs(cos_result.err / x if x else _fdiv(cos_result.err, x)) + sin_result.err, abs(x))
        result.err += 2.220446049250313e-16 * (abs(sx / x if x else _fdiv(sx, x)) + abs(_fdiv(cx, x * x)))
        return stat_cos if stat_cos != 0 else stat_sin if stat_sin != 0 else 0

def gsl_sf_bessel_y2_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.7718548704178658e-103:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < 0.5:
        y = x * x
        c1 = 0.16666666666666666
        c2 = 0.041666666666666664
        c3 = -0.006944444444444444
        c4 = 0.00028935185185185184
        c5 = -5.787037037037037e-06
        c6 = 6.889329805996472e-08
        c7 = -5.467722068251169e-10
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * c7))))))
        result.val = _fdiv(-3.0, x * x * x) * sum
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        cos_result = gsl_sf_result_struct()
        sin_result = gsl_sf_result_struct()
        stat_cos = gsl_sf_cos_e(x, cos_result)
        stat_sin = gsl_sf_sin_e(x, sin_result)
        sx = sin_result.val
        cx = cos_result.val
        a = _fdiv(3.0, x * x)
        result.val = ((1.0 - a) / x if x else _fdiv(1.0 - a, x)) * cx - a * sx
        result.err = cos_result.err * abs((1.0 - a) / x if x else _fdiv(1.0 - a, x)) + sin_result.err * abs(a)
        result.err += 2.220446049250313e-16 * (abs(cx / x if x else _fdiv(cx, x)) + abs(_fdiv(sx, x * x)))
        return stat_cos if stat_cos != 0 else stat_sin if stat_sin != 0 else 0

def gsl_sf_bessel_yl_e(l, x, result):
    if l < 0 or x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif l == 0:
        return gsl_sf_bessel_y0_e(x, result)
    elif l == 1:
        return gsl_sf_bessel_y1_e(x, result)
    elif l == 2:
        return gsl_sf_bessel_y2_e(x, result)
    elif x < 3.0:
        return bessel_yl_small_x(l, x, result)
    elif 6.055454452393343e-06 * x > l * l + l + 1.0:
        status = gsl_sf_bessel_Ynu_asympx_e(l + 0.5, x, result)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val *= pre
        result.err *= pre
        return status
    elif l > 40:
        status = gsl_sf_bessel_Ynu_asymp_Olver_e(l + 0.5, x, result)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val *= pre
        result.err *= pre
        return status
    else:
        r_by = gsl_sf_result_struct()
        r_bym = gsl_sf_result_struct()
        stat_1 = gsl_sf_bessel_y1_e(x, r_by)
        stat_0 = gsl_sf_bessel_y0_e(x, r_bym)
        bym = r_bym.val
        by = r_by.val
        for j in range(1, l):
            byp = ((2 * j + 1) / x if x else _fdiv(2 * j + 1, x)) * by - bym
            bym = by
            by = byp
        result.val = by
        result.err = abs(result.val) * (2.220446049250313e-16 + abs(r_by.err / r_by.val if r_by.val else _fdiv(r_by.err, r_by.val)) + abs(r_bym.err / r_bym.val if r_bym.val else _fdiv(r_bym.err, r_bym.val)))
        return stat_1 if stat_1 != 0 else stat_0 if stat_0 != 0 else 0

def gsl_sf_bessel_yl_array(lmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if lmax < 0 or x <= 0.0:
        gsl_error('error', 1)
        return 1
    elif lmax == 0:
        result = gsl_sf_result_struct()
        stat = gsl_sf_bessel_y0_e(x, result)
        result_array_b[result_array_o] = result.val
        return stat
    else:
        r_yell = gsl_sf_result_struct()
        r_yellm1 = gsl_sf_result_struct()
        stat_1 = gsl_sf_bessel_y1_e(x, r_yell)
        stat_0 = gsl_sf_bessel_y0_e(x, r_yellm1)
        yell = r_yell.val
        yellm1 = r_yellm1.val
        result_array_b[result_array_o] = yellm1
        result_array_b[result_array_o + 1] = yell
        for ell in range(1, lmax):
            yellp1 = ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * yell - yellm1
            result_array_b[result_array_o + (ell + 1)] = yellp1
            yellm1 = yell
            yell = yellp1
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0

def gsl_sf_bessel_y0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_y0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_y0_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_y1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_y1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_y1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_y2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_y2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_y2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_yl(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_yl_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_yl_e(l, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_olver import gsl_sf_bessel_Ynu_asymp_Olver_e
from ..specfunc.bessel import gsl_sf_bessel_Ynu_asympx_e
from ..specfunc.trig_.sin_cos import gsl_sf_cos_e, gsl_sf_sin_e
from ..specfunc.gamma_.gamma import gsl_sf_doublefact_e
from ..specfunc.pow_int import gsl_sf_pow_int
