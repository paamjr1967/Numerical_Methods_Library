"""Translated from specfunc/bessel_j.c of the GNU Scientific Library 2.9.
Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _hypot, _nan, _sin, _sqrt
from .._types import gsl_sf_result_struct

def gsl_sf_bessel_j0_e(x, result):
    ax = abs(x)
    if ax < 0.5:
        y = x * x
        c1 = -0.16666666666666666
        c2 = 0.008333333333333333
        c3 = -0.0001984126984126984
        c4 = 2.7557319223985893e-06
        c5 = -2.505210838544172e-08
        c6 = 1.6059043836821613e-10
        result.val = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * c6)))))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _sin(x) / x if x else _fdiv(_sin(x), x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_j1_e(x, result):
    ax = abs(x)
    if x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ax < 6.897728961372324e-308:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif ax < 0.25:
        y = x * x
        c1 = -0.1
        c2 = 0.0035714285714285713
        c3 = -6.613756613756614e-05
        c4 = 7.515632515632515e-07
        c5 = -5.7812557812557815e-09
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * c5))))
        result.val = x / 3.0 * sum
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        cos_x = _cos(x)
        sin_x = _sin(x)
        result.val = ((sin_x / x if x else _fdiv(sin_x, x)) - cos_x) / x if x else _fdiv((sin_x / x if x else _fdiv(sin_x, x)) - cos_x, x)
        result.err = 4.440892098500626e-16 * (abs(_fdiv(sin_x, x * x)) + abs(cos_x / x if x else _fdiv(cos_x, x)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_j2_e(x, result):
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
    elif ax < 1.3:
        y = x * x
        c1 = -0.07142857142857142
        c2 = 0.001984126984126984
        c3 = -3.0062530062530064e-05
        c4 = 2.8906278906278904e-07
        c5 = -1.9270852604185937e-09
        c6 = 9.44649637460095e-12
        c7 = -3.5513144265417105e-14
        c8 = 1.0569388174231281e-16
        c9 = -2.5529923126162515e-19
        sum = 1.0 + y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * (c6 + y * (c7 + y * (c8 + y * c9))))))))
        result.val = y / 15.0 * sum
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        cos_x = _cos(x)
        sin_x = _sin(x)
        f = _fdiv(3.0, x * x) - 1.0
        result.val = (f * sin_x - (3.0 * cos_x / x if x else _fdiv(3.0 * cos_x, x))) / x if x else _fdiv(f * sin_x - (3.0 * cos_x / x if x else _fdiv(3.0 * cos_x, x)), x)
        result.err = 4.440892098500626e-16 * (abs(f * sin_x / x if x else _fdiv(f * sin_x, x)) + 3.0 * abs(_fdiv(cos_x, x * x)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_bessel_jl_e(l, x, result):
    if l < 0 or x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 0.0 if l > 0 else 1.0
        result.err = 0.0
        return 0
    elif l == 0:
        return gsl_sf_bessel_j0_e(x, result)
    elif l == 1:
        return gsl_sf_bessel_j1_e(x, result)
    elif l == 2:
        return gsl_sf_bessel_j2_e(x, result)
    elif x * x < 10.0 * (l + 0.5) / 2.718281828459045:
        b = gsl_sf_result_struct()
        status = gsl_sf_bessel_IJ_taylor_e(l + 0.5, x, -1, 50, 2.220446049250313e-16, b)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val = pre * b.val
        result.err = pre * b.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return status
    elif 0.0001220703125 * x > l * l + l + 1.0:
        b = gsl_sf_result_struct()
        status = gsl_sf_bessel_Jnu_asympx_e(l + 0.5, x, b)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val = pre * b.val
        result.err = 4.440892098500626e-16 * abs(result.val) + pre * b.err
        return status
    elif l > 406.3746693038589:
        b = gsl_sf_result_struct()
        status = gsl_sf_bessel_Jnu_asymp_Olver_e(l + 0.5, x, b)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val = pre * b.val
        result.err = 4.440892098500626e-16 * abs(result.val) + pre * b.err
        return status
    elif x > 1000.0 and x > l * l:
        b = gsl_sf_result_struct()
        status = gsl_sf_bessel_Jnu_asympx_e(l + 0.5, x, b)
        pre = _sqrt(1.5707963267948966 / x if x else _fdiv(1.5707963267948966, x))
        result.val = pre * b.val
        result.err = 4.440892098500626e-16 * abs(result.val) + pre * b.err
        return status
    else:
        sgn = [0.0]
        ratio = [0.0]
        stat_CF1 = gsl_sf_bessel_J_CF1(l + 0.5, x, (ratio, 0), (sgn, 0))
        BESSEL_J_SMALL = 1.0020841800044864e-292
        jellp1 = BESSEL_J_SMALL * ratio[0]
        jell = BESSEL_J_SMALL
        for ell in range(l, 0, -1):
            jellm1 = -jellp1 + ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * jell
            jellp1 = jell
            jell = jellm1
        if abs(jell) > abs(jellp1):
            j0_result = gsl_sf_result_struct()
            stat_j0 = gsl_sf_bessel_j0_e(x, j0_result)
            pre = BESSEL_J_SMALL / jell if jell else _fdiv(BESSEL_J_SMALL, jell)
            result.val = j0_result.val * pre
            result.err = j0_result.err * abs(pre)
            result.err += 8.881784197001252e-16 * (0.5 * l + 1.0) * abs(result.val)
            return stat_j0 if stat_j0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
        else:
            j1_result = gsl_sf_result_struct()
            stat_j1 = gsl_sf_bessel_j1_e(x, j1_result)
            pre = BESSEL_J_SMALL / jellp1 if jellp1 else _fdiv(BESSEL_J_SMALL, jellp1)
            result.val = j1_result.val * pre
            result.err = j1_result.err * abs(pre)
            result.err += 8.881784197001252e-16 * (0.5 * l + 1.0) * abs(result.val)
            return stat_j1 if stat_j1 != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_bessel_jl_array(lmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if lmax < 0 or x < 0.0:
        for j in range(lmax + 1):
            result_array_b[result_array_o + j] = 0.0
        gsl_error('error', 1)
        return 1
    elif x == 0.0:
        for j in range(1, lmax + 1):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o] = 1.0
        return 0
    else:
        r_jellp1 = gsl_sf_result_struct()
        r_jell = gsl_sf_result_struct()
        stat_0 = gsl_sf_bessel_jl_e(lmax + 1, x, r_jellp1)
        stat_1 = gsl_sf_bessel_jl_e(lmax, x, r_jell)
        jellp1 = r_jellp1.val
        jell = r_jell.val
        result_array_b[result_array_o + lmax] = jell
        for ell in range(lmax, 1 - 1, -1):
            jellm1 = -jellp1 + ((2 * ell + 1) / x if x else _fdiv(2 * ell + 1, x)) * jell
            jellp1 = jell
            jell = jellm1
            result_array_b[result_array_o + (ell - 1)] = jellm1
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0

def gsl_sf_bessel_jl_steed_array(lmax, x, jl_x):
    jl_x_b, jl_x_o = jl_x or _N
    if lmax < 0 or x < 0.0:
        for j in range(lmax + 1):
            jl_x_b[jl_x_o + j] = 0.0
        gsl_error('error', 1)
        return 1
    elif x == 0.0:
        for j in range(1, lmax + 1):
            jl_x_b[jl_x_o + j] = 0.0
        jl_x_b[jl_x_o] = 1.0
        return 0
    elif x < 0.000244140625:
        inv_fact = 1.0
        x_l = 1.0
        for l in range(lmax + 1):
            jl_x_b[jl_x_o + l] = x_l * inv_fact
            jl_x_b[jl_x_o + l] *= 1.0 - _fdiv(0.5 * x * x, 2.0 * l + 3.0)
            inv_fact = _fdiv(inv_fact, 2.0 * l + 3.0)
            x_l *= x
        return 0
    else:
        x_inv = 1.0 / x if x else _fdiv(1.0, x)
        W = 2.0 * x_inv
        F = 1.0
        FP = (lmax + 1.0) * x_inv
        B = 2.0 * FP + x_inv
        end = B + 20000.0 * W
        D = 1.0 / B if B else _fdiv(1.0, B)
        del_ = -D
        FP += del_
        while True:
            B += W
            D = _fdiv(1.0, B - D)
            del_ *= B * D - 1.0
            FP += del_
            if D < 0.0:
                F = -F
            if B > end:
                gsl_error('error', 11)
                return 11
            if not abs(del_) >= abs(FP) * 2.220446049250313e-16:
                break
        FP *= F
        if lmax > 0:
            XP2 = FP
            PL = lmax * x_inv
            L = lmax
            jl_x_b[jl_x_o + lmax] = F
            for LP in range(1, lmax + 1):
                jl_x_b[jl_x_o + (L - 1)] = PL * jl_x_b[jl_x_o + L] + XP2
                FP = PL * jl_x_b[jl_x_o + (L - 1)] - jl_x_b[jl_x_o + L]
                XP2 = FP
                PL -= x_inv
                L -= 1
            F = jl_x_b[jl_x_o]
        W = _fdiv(x_inv, _hypot(FP, F))
        jl_x_b[jl_x_o] = W * F
        if lmax > 0:
            for L in range(1, lmax + 1):
                jl_x_b[jl_x_o + L] *= W
            else:
                L = max(1, lmax + 1)
        return 0

def gsl_sf_bessel_j0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_j0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_j0_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_j1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_j1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_j1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_j2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_j2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_j2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_bessel_jl(l, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_bessel_jl_e(l, x, result)
    if status != 0:
        gsl_error('gsl_sf_bessel_jl_e(l, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel import gsl_sf_bessel_IJ_taylor_e, gsl_sf_bessel_J_CF1, gsl_sf_bessel_Jnu_asympx_e
from ..specfunc.bessel_olver import gsl_sf_bessel_Jnu_asymp_Olver_e
