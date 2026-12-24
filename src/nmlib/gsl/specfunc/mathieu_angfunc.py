"""Translated from specfunc/mathieu_angfunc.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Lowell Johnson
Author:  L. Johnson
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _imod, _sin, _sqrt
from .._types import gsl_sf_result_struct

def gsl_sf_mathieu_ce_e(order, qq, zz, result):
    coeff = [0.0] * 100
    aa = gsl_sf_result_struct()
    norm = 0.0
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if qq == 0.0:
        norm = 1.0
        if order == 0:
            norm = _sqrt(2.0)
        fn = _cos(order * zz) / norm if norm else _fdiv(_cos(order * zz), norm)
        result.val = fn
        result.err = 4.440892098500626e-16
        factor = abs(fn)
        if factor > 1.0:
            result.err *= factor
        return 0
    if order < 0:
        order *= -1
    status = gsl_sf_mathieu_a_e(order, qq, aa)
    if status != 0:
        return status
    status = gsl_sf_mathieu_a_coeff(order, qq, aa.val, (coeff, 0))
    if status != 0:
        return status
    if even_odd == 0:
        fn = 0.0
        norm = coeff[0] * coeff[0]
        for ii in range(100):
            fn += coeff[ii] * _cos(2.0 * ii * zz)
            norm += coeff[ii] * coeff[ii]
    else:
        fn = 0.0
        for ii in range(100):
            fn += coeff[ii] * _cos((2.0 * ii + 1.0) * zz)
            norm += coeff[ii] * coeff[ii]
    norm = _sqrt(norm)
    fn = fn / norm if norm else _fdiv(fn, norm)
    result.val = fn
    result.err = 4.440892098500626e-16
    factor = abs(fn)
    if factor > 1.0:
        result.err *= factor
    return 0

def gsl_sf_mathieu_se_e(order, qq, zz, result):
    coeff = [0.0] * 100
    aa = gsl_sf_result_struct()
    norm = 0.0
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if order == 0:
        result.val = 0.0
        result.err = 0.0
        return 0
    if qq == 0.0:
        norm = 1.0
        fn = _sin(order * zz)
        result.val = fn
        result.err = 4.440892098500626e-16
        factor = abs(fn)
        if factor > 1.0:
            result.err *= factor
        return 0
    if order < 0:
        order *= -1
    status = gsl_sf_mathieu_b_e(order, qq, aa)
    if status != 0:
        return status
    status = gsl_sf_mathieu_b_coeff(order, qq, aa.val, (coeff, 0))
    if status != 0:
        return status
    if even_odd == 0:
        fn = 0.0
        for ii in range(100):
            norm += coeff[ii] * coeff[ii]
            fn += coeff[ii] * _sin(2.0 * (ii + 1) * zz)
    else:
        fn = 0.0
        for ii in range(100):
            norm += coeff[ii] * coeff[ii]
            fn += coeff[ii] * _sin((2.0 * ii + 1.0) * zz)
    norm = _sqrt(norm)
    fn = fn / norm if norm else _fdiv(fn, norm)
    result.val = fn
    result.err = 4.440892098500626e-16
    factor = abs(fn)
    if factor > 1.0:
        result.err *= factor
    return 0

def gsl_sf_mathieu_ce_array(nmin, nmax, qq, zz, work, result_array):
    result_array_b, result_array_o = result_array or _N
    coeff = [0.0] * 100
    aa = work.aa
    aa_b, aa_o = aa or _N
    for ii in range(nmax - nmin + 1):
        result_array_b[result_array_o + ii] = 0.0
    if work.size < nmax & 4294967295:
        gsl_error('Work space not large enough', 4)
        return 4
    if nmin < 0 or nmax < nmin:
        gsl_error('domain error', 1)
        return 1
    gsl_sf_mathieu_a_array(0, nmax, qq, work, aa)
    ii = 0
    order = nmin
    while order <= nmax:
        norm = 0.0
        even_odd = 0
        if _imod(order, 2) != 0:
            even_odd = 1
        if qq == 0.0:
            norm = 1.0
            if order == 0:
                norm = _sqrt(2.0)
            result_array_b[result_array_o + ii] = _cos(order * zz) / norm if norm else _fdiv(_cos(order * zz), norm)
            ii += 1
            order += 1
            continue
        status = gsl_sf_mathieu_a_coeff(order, qq, aa_b[aa_o + order], (coeff, 0))
        if status != 0:
            return status
        if even_odd == 0:
            norm = coeff[0] * coeff[0]
            for jj in range(100):
                result_array_b[result_array_o + ii] += coeff[jj] * _cos(2.0 * jj * zz)
                norm += coeff[jj] * coeff[jj]
        else:
            for jj in range(100):
                result_array_b[result_array_o + ii] += coeff[jj] * _cos((2.0 * jj + 1.0) * zz)
                norm += coeff[jj] * coeff[jj]
        norm = _sqrt(norm)
        result_array_b[result_array_o + ii] = result_array_b[result_array_o + ii] / norm if norm else _fdiv(result_array_b[result_array_o + ii], norm)
        ii += 1
        order += 1
    return 0

def gsl_sf_mathieu_se_array(nmin, nmax, qq, zz, work, result_array):
    result_array_b, result_array_o = result_array or _N
    coeff = [0.0] * 100
    bb = work.bb
    bb_b, bb_o = bb or _N
    for ii in range(nmax - nmin + 1):
        result_array_b[result_array_o + ii] = 0.0
    if work.size < nmax & 4294967295:
        gsl_error('Work space not large enough', 4)
        return 4
    if nmin < 0 or nmax < nmin:
        gsl_error('domain error', 1)
        return 1
    gsl_sf_mathieu_b_array(0, nmax, qq, work, bb)
    ii = 0
    order = nmin
    while order <= nmax:
        norm = 0.0
        even_odd = 0
        if _imod(order, 2) != 0:
            even_odd = 1
        if order == 0:
            norm = 1.0
            result_array_b[result_array_o + ii] = 0.0
            ii += 1
            order += 1
            continue
        if qq == 0.0:
            norm = 1.0
            result_array_b[result_array_o + ii] = _sin(order * zz)
            ii += 1
            order += 1
            continue
        status = gsl_sf_mathieu_b_coeff(order, qq, bb_b[bb_o + order], (coeff, 0))
        if status != 0:
            return status
        if even_odd == 0:
            for jj in range(100):
                result_array_b[result_array_o + ii] += coeff[jj] * _sin(2.0 * (jj + 1) * zz)
                norm += coeff[jj] * coeff[jj]
        else:
            for jj in range(100):
                result_array_b[result_array_o + ii] += coeff[jj] * _sin((2.0 * jj + 1.0) * zz)
                norm += coeff[jj] * coeff[jj]
        norm = _sqrt(norm)
        result_array_b[result_array_o + ii] = result_array_b[result_array_o + ii] / norm if norm else _fdiv(result_array_b[result_array_o + ii], norm)
        ii += 1
        order += 1
    return 0

def gsl_sf_mathieu_ce(order, qq, zz):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_ce_e(order, qq, zz, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_ce_e(order, qq, zz, &result)', status)
        return result.val
    return result.val

def gsl_sf_mathieu_se(order, qq, zz):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_se_e(order, qq, zz, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_se_e(order, qq, zz, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.mathieu_charv import gsl_sf_mathieu_a_array, gsl_sf_mathieu_a_e, gsl_sf_mathieu_b_array, gsl_sf_mathieu_b_e
from ..specfunc.mathieu_coeff import gsl_sf_mathieu_a_coeff, gsl_sf_mathieu_b_coeff
