"""Translated from specfunc/mathieu_radfunc.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Lowell Johnson
Author:  L. Johnson
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _imod, _pow, _sqrt
from .._types import gsl_sf_result_struct

def gsl_sf_mathieu_Mc_e(kind, order, qq, zz, result):
    maxerr = 1e-14
    pi = 3.141592653589793
    coeff = [0.0] * 100
    aa = gsl_sf_result_struct()
    if qq <= 0.0:
        gsl_error('q must be greater than zero', 4)
        return 4
    if kind < 1 or kind > 2:
        gsl_error('kind must be 1 or 2', 4)
        return 4
    amax = 0.0
    fn = 0.0
    u1 = _sqrt(qq) * _exp(-1.0 * zz)
    u2 = _sqrt(qq) * _exp(zz)
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    status = gsl_sf_mathieu_a_e(order, qq, aa)
    if status != 0:
        return status
    status = gsl_sf_mathieu_a_coeff(order, qq, aa.val, (coeff, 0))
    if status != 0:
        return status
    if even_odd == 0:
        for kk in range(100):
            amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
            if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                break
            j1c = gsl_sf_bessel_Jn(kk, u1)
            if kind == 1:
                z2c = gsl_sf_bessel_Jn(kk, u2)
            else:
                z2c = gsl_sf_bessel_Yn(kk, u2)
            fc = _pow(-1.0, 0.5 * order + kk) * coeff[kk]
            fn += fc * j1c * z2c
        fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
    else:
        for kk in range(100):
            amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
            if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                break
            j1c = gsl_sf_bessel_Jn(kk, u1)
            j1pc = gsl_sf_bessel_Jn(kk + 1, u1)
            if kind == 1:
                z2c = gsl_sf_bessel_Jn(kk, u2)
                z2pc = gsl_sf_bessel_Jn(kk + 1, u2)
            else:
                z2c = gsl_sf_bessel_Yn(kk, u2)
                z2pc = gsl_sf_bessel_Yn(kk + 1, u2)
            fc = _pow(-1.0, 0.5 * (order - 1) + kk) * coeff[kk]
            fn += fc * (j1c * z2pc + j1pc * z2c)
        fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
    result.val = fn
    result.err = 4.440892098500626e-16
    factor = abs(fn)
    if factor > 1.0:
        result.err *= factor
    return 0

def gsl_sf_mathieu_Ms_e(kind, order, qq, zz, result):
    maxerr = 1e-14
    pi = 3.141592653589793
    coeff = [0.0] * 100
    aa = gsl_sf_result_struct()
    if qq <= 0.0:
        gsl_error('q must be greater than zero', 4)
        return 4
    if kind < 1 or kind > 2:
        gsl_error('kind must be 1 or 2', 4)
        return 4
    if order == 0:
        result.val = 0.0
        result.err = 0.0
        return 0
    amax = 0.0
    fn = 0.0
    u1 = _sqrt(qq) * _exp(-1.0 * zz)
    u2 = _sqrt(qq) * _exp(zz)
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    status = gsl_sf_mathieu_b_e(order, qq, aa)
    if status != 0:
        return status
    status = gsl_sf_mathieu_b_coeff(order, qq, aa.val, (coeff, 0))
    if status != 0:
        return status
    if even_odd == 0:
        for kk in range(100):
            amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
            if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                break
            j1mc = gsl_sf_bessel_Jn(kk, u1)
            j1pc = gsl_sf_bessel_Jn(kk + 2, u1)
            if kind == 1:
                z2mc = gsl_sf_bessel_Jn(kk, u2)
                z2pc = gsl_sf_bessel_Jn(kk + 2, u2)
            else:
                z2mc = gsl_sf_bessel_Yn(kk, u2)
                z2pc = gsl_sf_bessel_Yn(kk + 2, u2)
            fc = _pow(-1.0, 0.5 * order + kk + 1.0) * coeff[kk]
            fn += fc * (j1mc * z2pc - j1pc * z2mc)
        fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
    else:
        for kk in range(100):
            amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
            if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                break
            j1c = gsl_sf_bessel_Jn(kk, u1)
            j1pc = gsl_sf_bessel_Jn(kk + 1, u1)
            if kind == 1:
                z2c = gsl_sf_bessel_Jn(kk, u2)
                z2pc = gsl_sf_bessel_Jn(kk + 1, u2)
            else:
                z2c = gsl_sf_bessel_Yn(kk, u2)
                z2pc = gsl_sf_bessel_Yn(kk + 1, u2)
            fc = _pow(-1.0, 0.5 * (order - 1) + kk) * coeff[kk]
            fn += fc * (j1c * z2pc - j1pc * z2c)
        fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
    result.val = fn
    result.err = 4.440892098500626e-16
    factor = abs(fn)
    if factor > 1.0:
        result.err *= factor
    return 0

def gsl_sf_mathieu_Mc_array(kind, nmin, nmax, qq, zz, work, result_array):
    result_array_b, result_array_o = result_array or _N
    maxerr = 1e-14
    pi = 3.141592653589793
    coeff = [0.0] * 100
    aa = work.aa
    aa_b, aa_o = aa or _N
    for ii in range(nmax - nmin + 1):
        result_array_b[result_array_o + ii] = 0.0
    if qq <= 0.0:
        gsl_error('q must be greater than zero', 4)
        return 4
    if kind < 1 or kind > 2:
        gsl_error('kind must be 1 or 2', 4)
        return 4
    amax = 0.0
    u1 = _sqrt(qq) * _exp(-1.0 * zz)
    u2 = _sqrt(qq) * _exp(zz)
    gsl_sf_mathieu_a_array(0, nmax, qq, work, aa)
    ii = 0
    order = nmin
    while order <= nmax:
        fn = 0.0
        even_odd = 0
        if _imod(order, 2) != 0:
            even_odd = 1
        status = gsl_sf_mathieu_a_coeff(order, qq, aa_b[aa_o + order], (coeff, 0))
        if status != 0:
            return status
        if even_odd == 0:
            for kk in range(100):
                amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
                if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                    break
                j1c = gsl_sf_bessel_Jn(kk, u1)
                if kind == 1:
                    z2c = gsl_sf_bessel_Jn(kk, u2)
                else:
                    z2c = gsl_sf_bessel_Yn(kk, u2)
                fc = _pow(-1.0, 0.5 * order + kk) * coeff[kk]
                fn += fc * j1c * z2c
            fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
        else:
            for kk in range(100):
                amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
                if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                    break
                j1c = gsl_sf_bessel_Jn(kk, u1)
                j1pc = gsl_sf_bessel_Jn(kk + 1, u1)
                if kind == 1:
                    z2c = gsl_sf_bessel_Jn(kk, u2)
                    z2pc = gsl_sf_bessel_Jn(kk + 1, u2)
                else:
                    z2c = gsl_sf_bessel_Yn(kk, u2)
                    z2pc = gsl_sf_bessel_Yn(kk + 1, u2)
                fc = _pow(-1.0, 0.5 * (order - 1) + kk) * coeff[kk]
                fn += fc * (j1c * z2pc + j1pc * z2c)
            fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
        result_array_b[result_array_o + ii] = fn
        ii += 1
        order += 1
    return 0

def gsl_sf_mathieu_Ms_array(kind, nmin, nmax, qq, zz, work, result_array):
    result_array_b, result_array_o = result_array or _N
    maxerr = 1e-14
    pi = 3.141592653589793
    coeff = [0.0] * 100
    bb = work.bb
    bb_b, bb_o = bb or _N
    for ii in range(nmax - nmin + 1):
        result_array_b[result_array_o + ii] = 0.0
    if qq <= 0.0:
        gsl_error('q must be greater than zero', 4)
        return 4
    if kind < 1 or kind > 2:
        gsl_error('kind must be 1 or 2', 4)
        return 4
    amax = 0.0
    u1 = _sqrt(qq) * _exp(-1.0 * zz)
    u2 = _sqrt(qq) * _exp(zz)
    gsl_sf_mathieu_b_array(0, nmax, qq, work, bb)
    ii = 0
    order = nmin
    while order <= nmax:
        fn = 0.0
        even_odd = 0
        if _imod(order, 2) != 0:
            even_odd = 1
        if order == 0:
            result_array_b[result_array_o + ii] = 0.0
            ii += 1
            order += 1
            continue
        status = gsl_sf_mathieu_b_coeff(order, qq, bb_b[bb_o + order], (coeff, 0))
        if status != 0:
            return status
        if even_odd == 0:
            for kk in range(100):
                amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
                if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                    break
                j1mc = gsl_sf_bessel_Jn(kk, u1)
                j1pc = gsl_sf_bessel_Jn(kk + 2, u1)
                if kind == 1:
                    z2mc = gsl_sf_bessel_Jn(kk, u2)
                    z2pc = gsl_sf_bessel_Jn(kk + 2, u2)
                else:
                    z2mc = gsl_sf_bessel_Yn(kk, u2)
                    z2pc = gsl_sf_bessel_Yn(kk + 2, u2)
                fc = _pow(-1.0, 0.5 * order + kk + 1.0) * coeff[kk]
                fn += fc * (j1mc * z2pc - j1pc * z2mc)
            fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
        else:
            for kk in range(100):
                amax = amax if amax > abs(coeff[kk]) else abs(coeff[kk])
                if (abs(coeff[kk]) / amax if amax else _fdiv(abs(coeff[kk]), amax)) < maxerr:
                    break
                j1c = gsl_sf_bessel_Jn(kk, u1)
                j1pc = gsl_sf_bessel_Jn(kk + 1, u1)
                if kind == 1:
                    z2c = gsl_sf_bessel_Jn(kk, u2)
                    z2pc = gsl_sf_bessel_Jn(kk + 1, u2)
                else:
                    z2c = gsl_sf_bessel_Yn(kk, u2)
                    z2pc = gsl_sf_bessel_Yn(kk + 1, u2)
                fc = _pow(-1.0, 0.5 * (order - 1) + kk) * coeff[kk]
                fn += fc * (j1c * z2pc - j1pc * z2c)
            fn *= _sqrt(pi / 2.0) / coeff[0] if coeff[0] else _fdiv(_sqrt(pi / 2.0), coeff[0])
        result_array_b[result_array_o + ii] = fn
        ii += 1
        order += 1
    return 0

def gsl_sf_mathieu_Mc(kind, order, qq, zz):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_Mc_e(kind, order, qq, zz, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_Mc_e(kind, order, qq, zz, &result)', status)
        return result.val
    return result.val

def gsl_sf_mathieu_Ms(kind, order, qq, zz):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_Ms_e(kind, order, qq, zz, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_Ms_e(kind, order, qq, zz, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_Jn import gsl_sf_bessel_Jn
from ..specfunc.bessel_Yn import gsl_sf_bessel_Yn
from ..specfunc.mathieu_charv import gsl_sf_mathieu_a_array, gsl_sf_mathieu_a_e, gsl_sf_mathieu_b_array, gsl_sf_mathieu_b_e
from ..specfunc.mathieu_coeff import gsl_sf_mathieu_a_coeff, gsl_sf_mathieu_b_coeff
