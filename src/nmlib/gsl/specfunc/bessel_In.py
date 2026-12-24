"""Translated from specfunc/bessel_In.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _inf
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_In_scaled_e(n, x, result):
    ax = abs(x)
    n = abs(n)
    if n == 0:
        return gsl_sf_bessel_I0_scaled_e(x, result)
    elif n == 1:
        return gsl_sf_bessel_I1_scaled_e(x, result)
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x * x < 10.0 * (n + 1.0) / 2.718281828459045:
        t = gsl_sf_result_struct()
        ex = _exp(-ax)
        stat_In = gsl_sf_bessel_IJ_taylor_e(float(n), ax, 1, 50, 2.220446049250313e-16, t)
        result.val = t.val * ex
        result.err = t.err * ex
        result.err += 4.440892098500626e-16 * abs(result.val)
        if x < 0.0 and n & 1:
            result.val = -result.val
        return stat_In
    elif n < 150 and ax < 10000000.0:
        I0_scaled = gsl_sf_result_struct()
        stat_I0 = gsl_sf_bessel_I0_scaled_e(ax, I0_scaled)
        rat = [0.0]
        stat_CF1 = gsl_sf_bessel_I_CF1_ser(float(n), ax, (rat, 0))
        Ikp1 = rat[0] * 1.4916681462400413e-154
        Ik = 1.4916681462400413e-154
        for k in range(n, 1 - 1, -1):
            Ikm1 = Ikp1 + (2.0 * k / ax if ax else _fdiv(2.0 * k, ax)) * Ik
            Ikp1 = Ik
            Ik = Ikm1
        result.val = I0_scaled.val * (1.4916681462400413e-154 / Ik if Ik else _fdiv(1.4916681462400413e-154, Ik))
        result.err = I0_scaled.err * (1.4916681462400413e-154 / Ik if Ik else _fdiv(1.4916681462400413e-154, Ik))
        result.err += 4.440892098500626e-16 * abs(result.val)
        if x < 0.0 and n & 1:
            result.val = -result.val
        return stat_I0 if stat_I0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
    elif (_fdiv(0.29, n * n) if _fdiv(0.29, n * n) < _fdiv(0.5, n * n + x * x) else _fdiv(0.5, n * n + x * x)) < 3.0277272261966714e-06:
        stat_as = gsl_sf_bessel_Inu_scaled_asymp_unif_e(float(n), ax, result)
        if x < 0.0 and n & 1:
            result.val = -result.val
        return stat_as
    else:
        nhi = 489
        r_Ikp1 = gsl_sf_result_struct()
        r_Ik = gsl_sf_result_struct()
        stat_a1 = gsl_sf_bessel_Inu_scaled_asymp_unif_e(nhi + 1.0, ax, r_Ikp1)
        stat_a2 = gsl_sf_bessel_Inu_scaled_asymp_unif_e(float(nhi), ax, r_Ik)
        Ikp1 = r_Ikp1.val
        Ik = r_Ik.val
        for k in range(nhi, n, -1):
            Ikm1 = Ikp1 + (2.0 * k / ax if ax else _fdiv(2.0 * k, ax)) * Ik
            Ikp1 = Ik
            Ik = Ikm1
        result.val = Ik
        result.err = Ik * ((r_Ikp1.err / r_Ikp1.val if r_Ikp1.val else _fdiv(r_Ikp1.err, r_Ikp1.val)) + (r_Ik.err / r_Ik.val if r_Ik.val else _fdiv(r_Ik.err, r_Ik.val)))
        if x < 0.0 and n & 1:
            result.val = -result.val
        return stat_a1 if stat_a1 != 0 else stat_a2 if stat_a2 != 0 else 0

def gsl_sf_bessel_In_scaled_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < nmin or nmin < 0:
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] = 0.0
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] = 0.0
        if nmin == 0:
            result_array_b[result_array_o] = 1.0
        return 0
    elif nmax == 0:
        I0_scaled = gsl_sf_result_struct()
        stat = gsl_sf_bessel_I0_scaled_e(x, I0_scaled)
        result_array_b[result_array_o] = I0_scaled.val
        return stat
    else:
        ax = abs(x)
        two_over_x = 2.0 / ax if ax else _fdiv(2.0, ax)
        r_Inp1 = gsl_sf_result_struct()
        r_In = gsl_sf_result_struct()
        stat_0 = gsl_sf_bessel_In_scaled_e(nmax + 1, ax, r_Inp1)
        stat_1 = gsl_sf_bessel_In_scaled_e(nmax, ax, r_In)
        Inp1 = r_Inp1.val
        In = r_In.val
        for n in range(nmax, nmin - 1, -1):
            result_array_b[result_array_o + (n - nmin)] = In
            Inm1 = Inp1 + n * two_over_x * In
            Inp1 = In
            In = Inm1
        if x < 0.0:
            for n in range(nmin, nmax + 1):
                if n & 1:
                    result_array_b[result_array_o + (n - nmin)] = -result_array_b[result_array_o + (n - nmin)]
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0

def gsl_sf_bessel_In_e(n_in, x, result):
    ax = abs(x)
    n = abs(n_in)
    In_scaled = gsl_sf_result_struct()
    stat_In_scaled = gsl_sf_bessel_In_scaled_e(n, ax, In_scaled)
    if ax > 708.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    else:
        ex = _exp(ax)
        result.val = ex * In_scaled.val
        result.err = ex * In_scaled.err
        result.err += ax * 2.220446049250313e-16 * abs(result.val)
        if x < 0.0 and n & 1:
            result.val = -result.val
        return stat_In_scaled

def gsl_sf_bessel_In_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    ax = abs(x)
    if ax > 708.782712893384:
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] = 0.0
        gsl_error('overflow', 16)
        return 16
    else:
        eax = _exp(ax)
        status = gsl_sf_bessel_In_scaled_array(nmin, nmax, x, result_array)
        for j in range(nmax - nmin + 1):
            result_array_b[result_array_o + j] *= eax
        return status

def gsl_sf_bessel_In_scaled(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_In_scaled_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_In_scaled_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_In(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_In_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_In_e(n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_I0 import gsl_sf_bessel_I0_scaled_e
from ..specfunc.bessel_I1 import gsl_sf_bessel_I1_scaled_e
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_I_CF1_ser, gsl_sf_bessel_Inu_scaled_asymp_unif_e
