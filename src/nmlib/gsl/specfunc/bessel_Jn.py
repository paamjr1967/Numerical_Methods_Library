"""Translated from specfunc/bessel_Jn.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_Jn_e(n, x, result):
    sign = 1
    if n < 0:
        n = -n
        if n & 1:
            sign = -sign
    if x < 0.0:
        x = -x
        if n & 1:
            sign = -sign
    if n == 0:
        b0 = gsl_sf_result_struct()
        stat_J0 = gsl_sf_bessel_J0_e(x, b0)
        result.val = sign * b0.val
        result.err = b0.err
        return stat_J0
    elif n == 1:
        b1 = gsl_sf_result_struct()
        stat_J1 = gsl_sf_bessel_J1_e(x, b1)
        result.val = sign * b1.val
        result.err = b1.err
        return stat_J1
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x * x < 10.0 * (n + 1.0) * 0.000740095979741405:
        b = gsl_sf_result_struct()
        status = gsl_sf_bessel_IJ_taylor_e(float(n), x, -1, 50, 2.220446049250313e-16, b)
        result.val = sign * b.val
        result.err = b.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return status
    elif 0.0001220703125 * x > n * n + 1.0:
        status = gsl_sf_bessel_Jnu_asympx_e(float(n), x, result)
        result.val *= sign
        return status
    elif n > 50:
        status = gsl_sf_bessel_Jnu_asymp_Olver_e(float(n), x, result)
        result.val *= sign
        return status
    elif x > 1000.0:
        status = gsl_sf_bessel_Jnu_asympx_e(float(n), x, result)
        result.val *= sign
        return status
    else:
        ratio = [0.0]
        sgn = [0.0]
        stat_CF1 = gsl_sf_bessel_J_CF1(float(n), x, (ratio, 0), (sgn, 0))
        Jkp1 = 1.4916681462400413e-154 * ratio[0]
        Jk = 1.4916681462400413e-154
        for k in range(n, 0, -1):
            Jkm1 = (2.0 * k / x if x else _fdiv(2.0 * k, x)) * Jk - Jkp1
            Jkp1 = Jk
            Jk = Jkm1
        if abs(Jkp1) > abs(Jk):
            b1 = gsl_sf_result_struct()
            stat_b = gsl_sf_bessel_J1_e(x, b1)
            ans = (b1.val / Jkp1 if Jkp1 else _fdiv(b1.val, Jkp1)) * 1.4916681462400413e-154
            err = (b1.err / Jkp1 if Jkp1 else _fdiv(b1.err, Jkp1)) * 1.4916681462400413e-154
        else:
            b0 = gsl_sf_result_struct()
            stat_b = gsl_sf_bessel_J0_e(x, b0)
            ans = (b0.val / Jk if Jk else _fdiv(b0.val, Jk)) * 1.4916681462400413e-154
            err = (b0.err / Jk if Jk else _fdiv(b0.err, Jk)) * 1.4916681462400413e-154
        result.val = sign * ans
        result.err = abs(err)
        return stat_CF1 if stat_CF1 != 0 else stat_b if stat_b != 0 else 0

def gsl_sf_bessel_Jn_array(nmin, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmin < 0 or nmax < nmin:
        for n in range(nmax, nmin - 1, -1):
            result_array_b[result_array_o + (n - nmin)] = 0.0
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        for n in range(nmax, nmin - 1, -1):
            result_array_b[result_array_o + (n - nmin)] = 0.0
        if nmin == 0:
            result_array_b[result_array_o] = 1.0
        return 0
    else:
        r_Jnp1 = gsl_sf_result_struct()
        r_Jn = gsl_sf_result_struct()
        stat_np1 = gsl_sf_bessel_Jn_e(nmax + 1, x, r_Jnp1)
        stat_n = gsl_sf_bessel_Jn_e(nmax, x, r_Jn)
        stat = stat_np1 if stat_np1 != 0 else stat_n if stat_n != 0 else 0
        Jnp1 = r_Jnp1.val
        Jn = r_Jn.val
        if stat == 0:
            for n in range(nmax, nmin - 1, -1):
                result_array_b[result_array_o + (n - nmin)] = Jn
                Jnm1 = -Jnp1 + (2.0 * n / x if x else _fdiv(2.0 * n, x)) * Jn
                Jnp1 = Jn
                Jn = Jnm1
        else:
            for n in range(nmax, nmin - 1, -1):
                result_array_b[result_array_o + (n - nmin)] = 0.0
        return stat

def gsl_sf_bessel_Jn(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_Jn_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_Jn_e(n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_J_CF1, gsl_sf_bessel_Jnu_asympx_e
from ..specfunc.bessel_J0 import gsl_sf_bessel_J0_e
from ..specfunc.bessel_J1 import gsl_sf_bessel_J1_e
from ..specfunc.bessel_olver import gsl_sf_bessel_Jnu_asymp_Olver_e
