"""Translated from specfunc/legendre_Qn.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _acos, _acosh, _fdiv, _log, _nan, _sqrt
from .._types import gsl_sf_result_struct

def legendreQ_CF1_xgt1(ell, a, b, x, result):
    RECUR_BIG = 1.3407807929942596e+154
    maxiter = 5000
    n = 1
    Anm2 = 1.0
    Bnm2 = 0.0
    Anm1 = 0.0
    Bnm1 = 1.0
    a1 = ell + 1.0 + a + b
    b1 = (2.0 * (ell + 1.0 + a) + 1.0) * x
    An = b1 * Anm1 + a1 * Anm2
    Bn = b1 * Bnm1 + a1 * Bnm2
    fn = An / Bn if Bn else _fdiv(An, Bn)
    while n < maxiter:
        n += 1
        Anm2 = Anm1
        Bnm2 = Bnm1
        Anm1 = An
        Bnm1 = Bn
        lna = ell + n + a
        an = b * b - lna * lna
        bn = (2.0 * lna + 1.0) * x
        An = bn * Anm1 + an * Anm2
        Bn = bn * Bnm1 + an * Bnm2
        if abs(An) > RECUR_BIG or abs(Bn) > RECUR_BIG:
            An = An / RECUR_BIG if RECUR_BIG else _fdiv(An, RECUR_BIG)
            Bn = Bn / RECUR_BIG if RECUR_BIG else _fdiv(Bn, RECUR_BIG)
            Anm1 = Anm1 / RECUR_BIG if RECUR_BIG else _fdiv(Anm1, RECUR_BIG)
            Bnm1 = Bnm1 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm1, RECUR_BIG)
            Anm2 = Anm2 / RECUR_BIG if RECUR_BIG else _fdiv(Anm2, RECUR_BIG)
            Bnm2 = Bnm2 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm2, RECUR_BIG)
        old_fn = fn
        fn = An / Bn if Bn else _fdiv(An, Bn)
        del_ = old_fn / fn if fn else _fdiv(old_fn, fn)
        if abs(del_ - 1.0) < 8.881784197001252e-16:
            break
    result[0][result[1]] = fn
    if n == maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def legendre_Ql_asymp_unif(ell, x, result):
    if x < 1.0:
        u = ell + 0.5
        th = _acos(x)
        Y0 = gsl_sf_result_struct()
        Y1 = gsl_sf_result_struct()
        if th < 0.0001220703125:
            B00 = (1.0 + th * th / 15.0) / 24.0
            pre = 1.0 + th * th / 12.0
        else:
            sin_th = _sqrt(1.0 - x * x)
            cot_th = x / sin_th if sin_th else _fdiv(x, sin_th)
            B00 = _fdiv(0.125 * (1.0 - th * cot_th), th * th)
            pre = _sqrt(th / sin_th if sin_th else _fdiv(th, sin_th))
        stat_Y0 = gsl_sf_bessel_Y0_e(u * th, Y0)
        stat_Y1 = gsl_sf_bessel_Y1_e(u * th, Y1)
        sum = -1.5707963267948966 * (Y0.val + (th / u if u else _fdiv(th, u)) * Y1.val * B00)
        stat_m = gsl_sf_multiply_e(pre, sum, result)
        result.err += 1.5707963267948966 * abs(pre) * (Y0.err + abs((th / u if u else _fdiv(th, u)) * B00) * Y1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_m if stat_m != 0 else stat_Y0 if stat_Y0 != 0 else stat_Y1 if stat_Y1 != 0 else 0
    else:
        u = ell + 0.5
        xi = _acosh(x)
        K0_scaled = gsl_sf_result_struct()
        K1_scaled = gsl_sf_result_struct()
        if xi < 0.0001220703125:
            B00 = (1.0 - xi * xi / 15.0) / 24.0
            pre = 1.0 - xi * xi / 12.0
        else:
            sinh_xi = _sqrt(x * x - 1.0)
            coth_xi = x / sinh_xi if sinh_xi else _fdiv(x, sinh_xi)
            B00 = _fdiv(-0.125 * (1.0 - xi * coth_xi), xi * xi)
            pre = _sqrt(xi / sinh_xi if sinh_xi else _fdiv(xi, sinh_xi))
        stat_K0 = gsl_sf_bessel_K0_scaled_e(u * xi, K0_scaled)
        stat_K1 = gsl_sf_bessel_K1_scaled_e(u * xi, K1_scaled)
        sum = K0_scaled.val - (xi / u if u else _fdiv(xi, u)) * K1_scaled.val * B00
        stat_e = gsl_sf_exp_mult_e(-u * xi, pre * sum, result)
        result.err = 2.220446049250313e-16 * abs(result.val) * abs(u * xi)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_e if stat_e != 0 else stat_K0 if stat_K0 != 0 else stat_K1 if stat_K1 != 0 else 0

def gsl_sf_legendre_Q0_e(x, result):
    if x <= -1.0 or x == 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x * x < 0.002460783300575925:
        c3 = 0.3333333333333333
        c5 = 0.2
        c7 = 0.14285714285714285
        c9 = 0.1111111111111111
        c11 = 0.09090909090909091
        y = x * x
        series = 1.0 + y * (c3 + y * (c5 + y * (c7 + y * (c9 + y * c11))))
        result.val = x * series
        result.err = 4.440892098500626e-16 * abs(x)
        return 0
    elif x < 1.0:
        result.val = 0.5 * _log(_fdiv(1.0 + x, 1.0 - x))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 10.0:
        result.val = 0.5 * _log(_fdiv(x + 1.0, x - 1.0))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x * 2.2250738585072014e-308 < 2.0:
        y = _fdiv(1.0, x * x)
        c1 = 0.3333333333333333
        c2 = 0.2
        c3 = 0.14285714285714285
        c4 = 0.1111111111111111
        c5 = 0.09090909090909091
        c6 = 0.07692307692307693
        c7 = 0.06666666666666667
        result.val = (1.0 / x if x else _fdiv(1.0, x)) * (1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * c7)))))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_legendre_Q1_e(x, result):
    if x <= -1.0 or x == 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x * x < 0.002460783300575925:
        c3 = 0.3333333333333333
        c5 = 0.2
        c7 = 0.14285714285714285
        c9 = 0.1111111111111111
        c11 = 0.09090909090909091
        y = x * x
        series = 1.0 + y * (c3 + y * (c5 + y * (c7 + y * (c9 + y * c11))))
        result.val = x * x * series - 1.0
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 1.0:
        result.val = 0.5 * x * _log(_fdiv(1.0 + x, 1.0 - x)) - 1.0
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 6.0:
        result.val = 0.5 * x * _log(_fdiv(x + 1.0, x - 1.0)) - 1.0
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x * 1.4916681462400413e-154 < 0.5715767664977295:
        y = _fdiv(1.0, x * x)
        c1 = 0.6
        c2 = 0.42857142857142855
        c3 = 0.3333333333333333
        c4 = 0.2727272727272727
        c5 = 0.23076923076923078
        c6 = 0.2
        c7 = 0.17647058823529413
        c8 = 0.15789473684210525
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * (c7 + y * c8)))))))
        result.val = _fdiv(sum, 3.0 * x * x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_legendre_Ql_e(l, x, result):
    if (x <= -1.0 or x == 1.0) or l < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif l == 0:
        return gsl_sf_legendre_Q0_e(x, result)
    elif l == 1:
        return gsl_sf_legendre_Q1_e(x, result)
    elif l > 100000:
        return legendre_Ql_asymp_unif(float(l), x, result)
    elif x < 1.0:
        Q0 = gsl_sf_result_struct()
        Q1 = gsl_sf_result_struct()
        stat_Q0 = gsl_sf_legendre_Q0_e(x, Q0)
        stat_Q1 = gsl_sf_legendre_Q1_e(x, Q1)
        Qellm1 = Q0.val
        Qell = Q1.val
        for ell in range(1, l):
            Qellp1 = _fdiv(x * (2.0 * ell + 1.0) * Qell - ell * Qellm1, ell + 1.0)
            Qellm1 = Qell
            Qell = Qellp1
        result.val = Qell
        result.err = 2.220446049250313e-16 * l * abs(result.val)
        return stat_Q0 if stat_Q0 != 0 else stat_Q1 if stat_Q1 != 0 else 0
    else:
        rat = [0.0]
        stat_CF1 = legendreQ_CF1_xgt1(l, 0.0, 0.0, x, (rat, 0))
        Qellp1 = rat[0] * 1.4916681462400413e-154
        Qell = 1.4916681462400413e-154
        for ell in range(l, 0, -1):
            Qellm1 = (x * (2.0 * ell + 1.0) * Qell - (ell + 1.0) * Qellp1) / ell if ell else _fdiv(x * (2.0 * ell + 1.0) * Qell - (ell + 1.0) * Qellp1, ell)
            Qellp1 = Qell
            Qell = Qellm1
        if abs(Qell) > abs(Qellp1):
            Q0 = gsl_sf_result_struct()
            stat_Q = gsl_sf_legendre_Q0_e(x, Q0)
            result.val = 1.4916681462400413e-154 * Q0.val / Qell if Qell else _fdiv(1.4916681462400413e-154 * Q0.val, Qell)
            result.err = l * 2.220446049250313e-16 * abs(result.val)
        else:
            Q1 = gsl_sf_result_struct()
            stat_Q = gsl_sf_legendre_Q1_e(x, Q1)
            result.val = 1.4916681462400413e-154 * Q1.val / Qellp1 if Qellp1 else _fdiv(1.4916681462400413e-154 * Q1.val, Qellp1)
            result.err = l * 2.220446049250313e-16 * abs(result.val)
        return stat_Q if stat_Q != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_legendre_Q0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_Q0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_Q0_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_Q1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_Q1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_Q1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_Ql(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_Ql_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_Ql_e(l, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_K0 import gsl_sf_bessel_K0_scaled_e
from ..specfunc.bessel_K1 import gsl_sf_bessel_K1_scaled_e
from ..specfunc.bessel_Y0 import gsl_sf_bessel_Y0_e
from ..specfunc.bessel_Y1 import gsl_sf_bessel_Y1_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_e
from ..specfunc.elementary import gsl_sf_multiply_e
