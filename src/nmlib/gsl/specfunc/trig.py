"""Translated from specfunc/trig.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _atan2, _cos, _exp, _fdiv, _floor, _inf, _log, _nan, _sin, _sqrt
from .._types import gsl_sf_result_struct

def sinh_series(x, result):
    y = x * x
    c0 = 0.16666666666666666
    c1 = 0.008333333333333333
    c2 = 0.0001984126984126984
    c3 = 2.7557319223985893e-06
    c4 = 2.505210838544172e-08
    c5 = 1.6059043836821613e-10
    c6 = 7.647163731819816e-13
    c7 = 2.8114572543455206e-15
    result[0][result[1]] = x * (1.0 + y * (c0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * c7))))))))
    return 0

def cosh_m1_series(x, result):
    y = x * x
    c0 = 0.5
    c1 = 0.041666666666666664
    c2 = 0.001388888888888889
    c3 = 2.48015873015873e-05
    c4 = 2.755731922398589e-07
    c5 = 2.08767569878681e-09
    c6 = 1.1470745597729725e-11
    c7 = 4.779477332387385e-14
    c8 = 1.5619206968586225e-16
    result[0][result[1]] = y * (c0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * (c7 + y * c8))))))))
    return 0

def gsl_sf_hypot_e(x, y, result):
    if gsl_isinf(x) or gsl_isinf(y):
        result.val = _inf
        result.err = 0.0
        return 0
    elif gsl_isnan(x) or gsl_isnan(y):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0 and y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        a = abs(x)
        b = abs(y)
        min_ = a if a < b else b
        max_ = a if a > b else b
        rat = min_ / max_ if max_ else _fdiv(min_, max_)
        root_term = _sqrt(1.0 + rat * rat)
        if max_ < (1.7976931348623157e+308 / root_term if root_term else _fdiv(1.7976931348623157e+308, root_term)):
            result.val = max_ * root_term
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        else:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16

def gsl_sf_complex_sin_e(zr, zi, szr, szi):
    if abs(zi) < 1.0:
        ch_m1 = [0.0]
        sh = [0.0]
        sinh_series(zi, (sh, 0))
        cosh_m1_series(zi, (ch_m1, 0))
        szr.val = _sin(zr) * (ch_m1[0] + 1.0)
        szi.val = _cos(zr) * sh[0]
        szr.err = 4.440892098500626e-16 * abs(szr.val)
        szi.err = 4.440892098500626e-16 * abs(szi.val)
        return 0
    elif abs(zi) < 709.782712893384:
        ex = _exp(zi)
        ch = 0.5 * (ex + (1.0 / ex if ex else _fdiv(1.0, ex)))
        sh = [0.5 * (ex - (1.0 / ex if ex else _fdiv(1.0, ex)))]
        szr.val = _sin(zr) * ch
        szi.val = _cos(zr) * sh[0]
        szr.err = 4.440892098500626e-16 * abs(szr.val)
        szi.err = 4.440892098500626e-16 * abs(szi.val)
        return 0
    else:
        szr.val = _inf
        szr.err = _inf
        szi.val = _inf
        szi.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_complex_cos_e(zr, zi, czr, czi):
    if abs(zi) < 1.0:
        ch_m1 = [0.0]
        sh = [0.0]
        sinh_series(zi, (sh, 0))
        cosh_m1_series(zi, (ch_m1, 0))
        czr.val = _cos(zr) * (ch_m1[0] + 1.0)
        czi.val = -_sin(zr) * sh[0]
        czr.err = 4.440892098500626e-16 * abs(czr.val)
        czi.err = 4.440892098500626e-16 * abs(czi.val)
        return 0
    elif abs(zi) < 709.782712893384:
        ex = _exp(zi)
        ch = 0.5 * (ex + (1.0 / ex if ex else _fdiv(1.0, ex)))
        sh = [0.5 * (ex - (1.0 / ex if ex else _fdiv(1.0, ex)))]
        czr.val = _cos(zr) * ch
        czi.val = -_sin(zr) * sh[0]
        czr.err = 4.440892098500626e-16 * abs(czr.val)
        czi.err = 4.440892098500626e-16 * abs(czi.val)
        return 0
    else:
        czr.val = _inf
        czr.err = _inf
        czi.val = _inf
        czi.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_complex_logsin_e(zr, zi, lszr, lszi):
    if zi > 60.0:
        lszr.val = -0.6931471805599453 + zi
        lszi.val = 1.5707963267948966 - zr
        lszr.err = 4.440892098500626e-16 * abs(lszr.val)
        lszi.err = 4.440892098500626e-16 * abs(lszi.val)
    elif zi < -60.0:
        lszr.val = -0.6931471805599453 - zi
        lszi.val = -1.5707963267948966 + zr
        lszr.err = 4.440892098500626e-16 * abs(lszr.val)
        lszi.err = 4.440892098500626e-16 * abs(lszi.val)
    else:
        sin_r = gsl_sf_result_struct()
        sin_i = gsl_sf_result_struct()
        gsl_sf_complex_sin_e(zr, zi, sin_r, sin_i)
        status = gsl_sf_complex_log_e(sin_r.val, sin_i.val, lszr, lszi)
        if status == 1:
            lszr.val = _nan
            lszr.err = _nan
            lszi.val = _nan
            lszi.err = _nan
            gsl_error('domain error', 1)
            return 1
    return gsl_sf_angle_restrict_symm_e((_Field(lszi, 'val'), 0))

def gsl_sf_lnsinh_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif abs(x) < 1.0:
        eps = [0.0]
        sinh_series(x, (eps, 0))
        result.val = _log(eps[0])
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 18.021826694558577:
        result.val = x + _log(0.5 * (1.0 - _exp(-2.0 * x)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = -0.6931471805599453 + x
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_lncosh_e(x, result):
    if abs(x) < 1.0:
        eps = [0.0]
        cosh_m1_series(x, (eps, 0))
        return gsl_sf_log1p_e(eps[0], result)
    elif abs(x) < 18.021826694558577:
        result.val = abs(x) + _log(0.5 * (1.0 + _exp(-2.0 * abs(x))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = -0.6931471805599453 + abs(x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_polar_to_rect(r, theta, x, y):
    t = [theta]
    status = gsl_sf_angle_restrict_symm_e((t, 0))
    c = _cos(t[0])
    s = _sin(t[0])
    x.val = r * _cos(t[0])
    y.val = r * _sin(t[0])
    x.err = r * abs(s * 2.220446049250313e-16 * t[0])
    x.err += 4.440892098500626e-16 * abs(x.val)
    y.err = r * abs(c * 2.220446049250313e-16 * t[0])
    y.err += 4.440892098500626e-16 * abs(y.val)
    return status

def gsl_sf_rect_to_polar(x, y, r, theta):
    stat_h = gsl_sf_hypot_e(x, y, r)
    if r.val > 0.0:
        theta.val = _atan2(y, x)
        theta.err = 4.440892098500626e-16 * abs(theta.val)
        return stat_h
    else:
        theta.val = _nan
        theta.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_angle_restrict_symm_err_e(theta, result):
    P1 = 3.141592502593994
    P2 = 1.5099578831723193e-07
    P3 = 1.0780605716316238e-14
    TwoPi = 2.0 * (P1 + P2 + P3)
    y = (1 if theta >= 0.0 else -1) * 2 * _floor(abs(theta) / TwoPi if TwoPi else _fdiv(abs(theta), TwoPi))
    r = theta - y * P1 - y * P2 - y * P3
    if r > 3.141592653589793:
        r = r - 2.0 * P1 - 2.0 * P2 - 2.0 * P3
    elif r < -3.141592653589793:
        r = r + 2.0 * P1 + 2.0 * P2 + 2.0 * P3
    result.val = r
    if abs(theta) > 281474976710656.0:
        result.val = _nan
        result.err = _nan
        gsl_error('error', 17)
        return 17
    elif abs(theta) > 4194304.0:
        result.err = 4.440892098500626e-16 * abs(result.val - theta)
        return 0
    else:
        delta = abs(result.val - theta)
        result.err = 4.440892098500626e-16 * (delta if delta < 3.141592653589793 else 3.141592653589793)
        return 0

def gsl_sf_angle_restrict_pos_err_e(theta, result):
    P1 = 3.141592502593994
    P2 = 1.5099578831723193e-07
    P3 = 1.0780605716316238e-14
    TwoPi = 2.0 * (P1 + P2 + P3)
    y = 2.0 * _floor(theta / TwoPi if TwoPi else _fdiv(theta, TwoPi))
    r = theta - y * P1 - y * P2 - y * P3
    if r > TwoPi:
        r = r - 2.0 * P1 - 2.0 * P2 - 2.0 * P3
    elif r < 0.0:
        r = r + 2.0 * P1 + 2.0 * P2 + 2.0 * P3
    result.val = r
    if abs(theta) > 281474976710656.0:
        result.val = _nan
        result.err = abs(result.val)
        gsl_error('error', 17)
        return 17
    elif abs(theta) > 4194304.0:
        result.err = 2.220446049250313e-16 * abs(result.val - theta)
        return 0
    else:
        delta = abs(result.val - theta)
        result.err = 4.440892098500626e-16 * (delta if delta < 3.141592653589793 else 3.141592653589793)
        return 0

def gsl_sf_angle_restrict_symm_e(theta):
    r = gsl_sf_result_struct()
    stat = gsl_sf_angle_restrict_symm_err_e(theta[0][theta[1]], r)
    theta[0][theta[1]] = r.val
    return stat

def gsl_sf_angle_restrict_pos_e(theta):
    r = gsl_sf_result_struct()
    stat = gsl_sf_angle_restrict_pos_err_e(theta[0][theta[1]], r)
    theta[0][theta[1]] = r.val
    return stat

def gsl_sf_hypot(x, y):
    result = gsl_sf_result_struct()
    status = gsl_sf_hypot_e(x, y, result)
    if status != 0:
        gsl_error('gsl_sf_hypot_e(x, y, &result)', status)
        return result.val
    return result.val

def gsl_sf_lnsinh(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lnsinh_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lnsinh_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_lncosh(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lncosh_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lncosh_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_angle_restrict_symm(theta):
    result = [theta]
    status = gsl_sf_angle_restrict_symm_e((result, 0))
    if status != 0:
        gsl_error('gsl_sf_angle_restrict_symm_e(&result)', status)
        return result[0]
    return result[0]

def gsl_sf_angle_restrict_pos(theta):
    result = [theta]
    status = gsl_sf_angle_restrict_pos_e((result, 0))
    if status != 0:
        gsl_error('gsl_sf_angle_restrict_pos_e(&result)', status)
        return result[0]
    return result[0]
from .._err import gsl_error
from ..sys.infnan import gsl_isinf, gsl_isnan
from ..specfunc.log import gsl_sf_complex_log_e
from ..specfunc.log_.log1p import gsl_sf_log1p_e
