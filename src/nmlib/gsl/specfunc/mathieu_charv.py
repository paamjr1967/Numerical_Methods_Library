"""Translated from specfunc/mathieu_charv.c of the GNU Scientific Library 2.9.
Copyright (C) 2002, 2009 Lowell Johnson
Author:  L. Johnson
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _acos, _cos, _fdiv, _i32, _idiv, _imod, _int, _pow, _sqrt
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_sf_result_struct

def ceer(order, qq, aa, nterms):
    if order == 0:
        term = 0.0
    else:
        term = 2.0 * qq * qq / aa if aa else _fdiv(2.0 * qq * qq, aa)
        if order != 2:
            n1 = _idiv(order, 2) - 1
            for ii in range(n1):
                term = _fdiv(qq * qq, aa - 4.0 * (ii + 1) * (ii + 1) - term)
    term += order * order
    term1 = 0.0
    for ii in range(nterms):
        term1 = _fdiv(qq * qq, aa - (order + 2.0 * (nterms - ii)) * (order + 2.0 * (nterms - ii)) - term1)
    if order == 0:
        term1 *= 2.0
    return term + term1 - aa

def ceor(order, qq, aa, nterms):
    term = qq
    n1 = _int(float(order) / 2.0 - 0.5)
    for ii in range(n1):
        term = _fdiv(qq * qq, aa - (2.0 * ii + 1.0) * (2.0 * ii + 1.0) - term)
    term += order * order
    term1 = 0.0
    for ii in range(nterms):
        term1 = _fdiv(qq * qq, aa - (order + 2.0 * (nterms - ii)) * (order + 2.0 * (nterms - ii)) - term1)
    return term + term1 - aa

def seer(order, qq, aa, nterms):
    term = 0.0
    n1 = _idiv(order, 2) - 1
    for ii in range(n1):
        term = _fdiv(qq * qq, aa - 4.0 * (ii + 1) * (ii + 1) - term)
    term += order * order
    term1 = 0.0
    for ii in range(nterms):
        term1 = _fdiv(qq * qq, aa - (order + 2.0 * (nterms - ii)) * (order + 2.0 * (nterms - ii)) - term1)
    return term + term1 - aa

def seor(order, qq, aa, nterms):
    term = -1.0 * qq
    n1 = _int(float(order) / 2.0 - 0.5)
    for ii in range(n1):
        term = _fdiv(qq * qq, aa - (2.0 * ii + 1.0) * (2.0 * ii + 1.0) - term)
    term += order * order
    term1 = 0.0
    for ii in range(nterms):
        term1 = _fdiv(qq * qq, aa - (order + 2.0 * (nterms - ii)) * (order + 2.0 * (nterms - ii)) - term1)
    return term + term1 - aa

def asymptotic(order, qq):
    nn = float(2 * order + 1)
    n2 = nn * nn
    n4 = n2 * n2
    n6 = n4 * n2
    hh = 2.0 * _sqrt(qq)
    ah = 16.0 * hh
    ah2 = ah * ah
    ah3 = ah2 * ah
    ah4 = ah3 * ah
    ah5 = ah4 * ah
    asymp = -2.0 * qq + nn * hh - 0.125 * (n2 + 1.0)
    asymp -= 0.25 * nn * (n2 + 3.0) / ah if ah else _fdiv(0.25 * nn * (n2 + 3.0), ah)
    asymp -= 0.25 * (5.0 * n4 + 34.0 * n2 + 9.0) / ah2 if ah2 else _fdiv(0.25 * (5.0 * n4 + 34.0 * n2 + 9.0), ah2)
    asymp -= 0.25 * nn * (33.0 * n4 + 410.0 * n2 + 405.0) / ah3 if ah3 else _fdiv(0.25 * nn * (33.0 * n4 + 410.0 * n2 + 405.0), ah3)
    asymp -= (63.0 * n6 + 1260.0 * n4 + 2943.0 * n2 + 486.0) / ah4 if ah4 else _fdiv(63.0 * n6 + 1260.0 * n4 + 2943.0 * n2 + 486.0, ah4)
    asymp -= nn * (527.0 * n6 + 15617.0 * n4 + 69001.0 * n2 + 41607.0) / ah5 if ah5 else _fdiv(nn * (527.0 * n6 + 15617.0 * n4 + 69001.0 * n2 + 41607.0), ah5)
    return asymp

def solve_cubic(c2, c1, c0):
    qq = (3.0 * c1 - c2 * c2) / 9.0
    rr = (9.0 * c2 * c1 - 27.0 * c0 - 2.0 * c2 * c2 * c2) / 54.0
    ww = qq * qq * qq + rr * rr
    if ww >= 0.0:
        t1 = rr + _sqrt(ww)
        ss = (abs(t1) / t1 if t1 else _fdiv(abs(t1), t1)) * _pow(abs(t1), 0.3333333333333333)
        t1 = rr - _sqrt(ww)
        tt = (abs(t1) / t1 if t1 else _fdiv(abs(t1), t1)) * _pow(abs(t1), 0.3333333333333333)
    else:
        theta = _acos(_fdiv(rr, _sqrt(-qq * qq * qq)))
        ss = 2.0 * _sqrt(-qq) * _cos((theta + 12.566370614359172) / 3.0)
        tt = 0.0
    return ss + tt - c2 / 3.0

def approx_c(order, qq):
    if order < 0:
        gsl_error('Undefined order for Mathieu function', 4)
        return 0.0
    if order == 0:
        if qq <= 4.0:
            return 2.0 - _sqrt(4.0 + 2.0 * qq * qq)
        else:
            return asymptotic(order, qq)
    elif order == 1:
        if qq <= 4.0:
            return 5.0 + 0.5 * (qq - _sqrt(5.0 * qq * qq - 16.0 * qq + 64.0))
        else:
            return asymptotic(order, qq)
    elif order == 2:
        if qq <= 3.0:
            c2 = -8.0
            c1 = -48.0 - 3.0 * qq * qq
            c0 = 20.0 * qq * qq
        else:
            return asymptotic(order, qq)
    elif order == 3:
        if qq <= 6.25:
            c2 = -qq - 8.0
            c1 = 16.0 * qq - 128.0 - 2.0 * qq * qq
            c0 = qq * qq * (qq + 8.0)
        else:
            return asymptotic(order, qq)
    elif order < 70:
        if 1.7 * order > 2.0 * _sqrt(qq):
            n2 = float(order * order)
            n22 = (n2 - 1.0) * (n2 - 1.0)
            q2 = qq * qq
            q4 = q2 * q2
            approx = n2 + _fdiv(0.5 * q2, n2 - 1.0)
            approx += _fdiv((5.0 * n2 + 7.0) * q4, 32.0 * n22 * (n2 - 1.0) * (n2 - 4.0))
            approx += _fdiv((9.0 * n2 * n2 + 58.0 * n2 + 29.0) * q4 * q2, 64.0 * n22 * n22 * (n2 - 1.0) * (n2 - 4.0) * (n2 - 9.0))
            if 1.4 * order < 2.0 * _sqrt(qq):
                approx += asymptotic(order, qq)
                approx *= 0.5
        else:
            approx = asymptotic(order, qq)
        return approx
    else:
        return float(order * order)
    approx = solve_cubic(c2, c1, c0)
    if approx < 0.0 and _sqrt(qq) > 0.1 * order:
        return asymptotic(order - 1, qq)
    else:
        return order * order + abs(approx)

def approx_s(order, qq):
    if order < 1:
        gsl_error('Undefined order for Mathieu function', 4)
        return 0.0
    if order == 1:
        if qq <= 4.0:
            return 5.0 - 0.5 * (qq + _sqrt(5.0 * qq * qq + 16.0 * qq + 64.0))
        else:
            return asymptotic(order - 1, qq)
    elif order == 2:
        if qq <= 5.0:
            return 10.0 - _sqrt(36.0 + qq * qq)
        else:
            return asymptotic(order - 1, qq)
    elif order == 3:
        if qq <= 6.25:
            c2 = qq - 8.0
            c1 = -128.0 - 16.0 * qq - 2.0 * qq * qq
            c0 = qq * qq * (8.0 - qq)
        else:
            return asymptotic(order - 1, qq)
    elif order < 70:
        if 1.7 * order > 2.0 * _sqrt(qq):
            n2 = float(order * order)
            n22 = (n2 - 1.0) * (n2 - 1.0)
            q2 = qq * qq
            q4 = q2 * q2
            approx = n2 + _fdiv(0.5 * q2, n2 - 1.0)
            approx += _fdiv((5.0 * n2 + 7.0) * q4, 32.0 * n22 * (n2 - 1.0) * (n2 - 4.0))
            approx += _fdiv((9.0 * n2 * n2 + 58.0 * n2 + 29.0) * q4 * q2, 64.0 * n22 * n22 * (n2 - 1.0) * (n2 - 4.0) * (n2 - 9.0))
            if 1.4 * order < 2.0 * _sqrt(qq):
                approx += asymptotic(order - 1, qq)
                approx *= 0.5
        else:
            approx = asymptotic(order - 1, qq)
        return approx
    else:
        return float(order * order)
    approx = solve_cubic(c2, c1, c0)
    if approx < 0.0 and _sqrt(qq) > 0.1 * order:
        return asymptotic(order - 1, qq)
    else:
        return order * order + abs(approx)

def gsl_sf_mathieu_a_e(order, qq, result):
    nterms = 50
    counter = 0
    maxcount = 1000
    dir = 0
    da = 0.025
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if qq == 0.0:
        result.val = float(order * order)
        result.err = 0.0
        return 0
    if order < 0:
        order *= -1
    if qq < 0.0:
        if even_odd == 0:
            return gsl_sf_mathieu_a_e(order, -qq, result)
        else:
            return gsl_sf_mathieu_b_e(order, -qq, result)
    aa_approx = approx_c(order, qq)
    aa = aa_approx
    aa_orig = aa
    while counter < maxcount:
        a1 = aa + 0.001
        ii = 0
        if even_odd == 0:
            fa1 = ceer(order, qq, a1, nterms)
        else:
            fa1 = ceor(order, qq, a1, nterms)
        while True:
            if even_odd == 0:
                fa = ceer(order, qq, aa, nterms)
            else:
                fa = ceor(order, qq, aa, nterms)
            a2 = a1
            a1 = aa
            if fa == fa1:
                result.err = 2.220446049250313e-16
                break
            aa -= _fdiv(aa - a2, fa - fa1) * fa
            dela = abs(aa - a2)
            if dela < 2.220446049250313e-16:
                result.err = 2.220446049250313e-16
                break
            if ii > 40:
                result.err = dela
                break
            fa1 = fa
            ii += 1
        if abs(aa - aa_orig) > 3.0 + 0.01 * order * abs(aa_orig) or (order > 10 and abs(aa - aa_orig) > 1.5 * order):
            counter += 1
            if counter == maxcount:
                result.err = abs(aa - aa_orig)
                break
            if aa > aa_orig:
                if dir == 1:
                    da = da / 2.0
                dir = -1
            else:
                if dir == -1:
                    da = da / 2.0
                dir = 1
            aa_approx += dir * da * counter
            aa = aa_approx
            continue
        else:
            break
    result.val = aa
    if counter == maxcount:
        gsl_error('Wrong characteristic Mathieu value', 5)
        return 5
    return 0

def gsl_sf_mathieu_b_e(order, qq, result):
    nterms = 50
    counter = 0
    maxcount = 1000
    dir = 0
    da = 0.025
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if order == 0:
        gsl_error('Characteristic value undefined for order 0', 5)
        return 5
    if qq == 0.0:
        result.val = float(order * order)
        result.err = 0.0
        return 0
    if order < 0:
        order *= -1
    if qq < 0.0:
        if even_odd == 0:
            return gsl_sf_mathieu_b_e(order, -qq, result)
        else:
            return gsl_sf_mathieu_a_e(order, -qq, result)
    aa_approx = approx_s(order, qq)
    aa = aa_approx
    aa_orig = aa
    while counter < maxcount:
        a1 = aa + 0.001
        ii = 0
        if even_odd == 0:
            fa1 = seer(order, qq, a1, nterms)
        else:
            fa1 = seor(order, qq, a1, nterms)
        while True:
            if even_odd == 0:
                fa = seer(order, qq, aa, nterms)
            else:
                fa = seor(order, qq, aa, nterms)
            a2 = a1
            a1 = aa
            if fa == fa1:
                result.err = 2.220446049250313e-16
                break
            aa -= _fdiv(aa - a2, fa - fa1) * fa
            dela = abs(aa - a2)
            if dela < 1e-18:
                result.err = 2.220446049250313e-16
                break
            if ii > 40:
                result.err = dela
                break
            fa1 = fa
            ii += 1
        if abs(aa - aa_orig) > 3.0 + 0.01 * order * abs(aa_orig) or (order > 10 and abs(aa - aa_orig) > 1.5 * order):
            counter += 1
            if counter == maxcount:
                result.err = abs(aa - aa_orig)
                break
            if aa > aa_orig:
                if dir == 1:
                    da = da / 2.0
                dir = -1
            else:
                if dir == -1:
                    da = da / 2.0
                dir = 1
            aa_approx += dir * da * counter
            aa = aa_approx
            continue
        else:
            break
    result.val = aa
    if counter == maxcount:
        gsl_error('Wrong characteristic Mathieu value', 5)
        return 5
    return 0

def figi(nn, tt, dd, ee, e2):
    tt_b, tt_o = tt or _N
    dd_b, dd_o = dd or _N
    ee_b, ee_o = ee or _N
    e2_b, e2_o = e2 or _N
    for ii in range(nn):
        if ii != 0:
            e2_b[e2_o + ii] = tt_b[tt_o + 3 * ii] * tt_b[tt_o + (3 * (ii - 1) + 2)]
            if e2_b[e2_o + ii] < 0.0:
                return nn + ii
            if e2_b[e2_o + ii] == 0.0 and (tt_b[tt_o + 3 * ii] != 0.0 or tt_b[tt_o + (3 * (ii - 1) + 2)] != 0.0):
                return -1 * (3 * nn + ii)
            ee_b[ee_o + ii] = _sqrt(e2_b[e2_o + ii])
        dd_b[dd_o + ii] = tt_b[tt_o + (3 * ii + 1)]
    return 0

def gsl_sf_mathieu_a_array(order_min, order_max, qq, work, result_array):
    result_array_b, result_array_o = result_array or _N
    even_order = work.even_order
    odd_order = work.odd_order
    extra_values = work.extra_values & 4294967295
    tt = work.tt
    tt_b, tt_o = tt or _N
    dd = work.dd
    dd_b, dd_o = dd or _N
    ee = work.ee
    ee_b, ee_o = ee or _N
    e2 = work.e2
    zz = work.zz
    zz_b, zz_o = zz or _N
    aa = work.aa
    aa_b, aa_o = aa or _N
    mat = _gsl_matrix_view()
    evec = _gsl_matrix_view()
    eval = _gsl_vector_view()
    wmat = work.wmat
    if (order_max & 18446744073709551615 > work.size or order_max <= order_min) or order_min < 0:
        gsl_error('invalid range [order_min,order_max]', 4)
        return 4
    tt_b[tt_o] = 0.0
    tt_b[tt_o + 1] = 0.0
    tt_b[tt_o + 2] = qq
    for ii in range(1, even_order - 1 & 4294967295):
        tt_b[tt_o + 3 * ii] = qq
        tt_b[tt_o + (3 * ii + 1)] = float(4 * ii * ii & 4294967295)
        tt_b[tt_o + (3 * ii + 2)] = qq
    tt_b[tt_o + (3 * even_order - 3)] = qq
    tt_b[tt_o + (3 * even_order - 2)] = float(4 * (even_order - 1) * (even_order - 1) & 4294967295)
    tt_b[tt_o + (3 * even_order - 1)] = 0.0
    tt_b[tt_o + 3] *= 2.0
    status = figi(_i32(even_order), tt, dd, ee, e2)
    if status:
        gsl_error('Internal error in tridiagonal Mathieu matrix', 5)
        return 5
    for ii in range(even_order * even_order & 4294967295):
        zz_b[zz_o + ii] = 0.0
    zz_b[zz_o] = dd_b[dd_o]
    zz_b[zz_o + 1] = ee_b[ee_o + 1]
    for ii in range(1, even_order - 1 & 4294967295):
        zz_b[zz_o + (ii * even_order + ii - 1)] = ee_b[ee_o + ii]
        zz_b[zz_o + (ii * even_order + ii)] = dd_b[dd_o + ii]
        zz_b[zz_o + (ii * even_order + ii + 1)] = ee_b[ee_o + (ii + 1)]
    zz_b[zz_o + (even_order * (even_order - 1) + even_order - 2)] = ee_b[ee_o + (even_order - 1)]
    zz_b[zz_o + (even_order * even_order - 1)] = dd_b[dd_o + (even_order - 1)]
    mat = gsl_matrix_view_array(zz, even_order, even_order)
    eval = gsl_vector_subvector(work.eval, 0, even_order)
    evec = gsl_matrix_submatrix(work.evec, 0, 0, even_order, even_order)
    gsl_eigen_symmv(mat.matrix, eval.vector, evec.matrix, wmat)
    gsl_eigen_symmv_sort(eval.vector, evec.matrix, 0)
    for ii in range(even_order - extra_values & 4294967295):
        aa_b[aa_o + 2 * ii] = eval.vector.data[0][eval.vector.data[1] + ii * eval.vector.stride]
    for ii in range(odd_order * odd_order & 4294967295):
        zz_b[zz_o + ii] = 0.0
    for ii in range(odd_order):
        for jj in range(odd_order):
            if ii == jj:
                zz_b[zz_o + (ii * odd_order + jj)] = float((2 * ii + 1) * (2 * ii + 1) & 4294967295)
            elif ii == jj + 1 & 4294967295 or ii + 1 & 4294967295 == jj:
                zz_b[zz_o + (ii * odd_order + jj)] = qq
    zz_b[zz_o] += qq
    mat = gsl_matrix_view_array(zz, odd_order, odd_order)
    eval = gsl_vector_subvector(work.eval, 0, odd_order)
    evec = gsl_matrix_submatrix(work.evec, 0, 0, odd_order, odd_order)
    gsl_eigen_symmv(mat.matrix, eval.vector, evec.matrix, wmat)
    gsl_eigen_symmv_sort(eval.vector, evec.matrix, 0)
    for ii in range(odd_order - extra_values & 4294967295):
        aa_b[aa_o + (2 * ii + 1)] = eval.vector.data[0][eval.vector.data[1] + ii * eval.vector.stride]
    for ii in range(order_min & 4294967295, (order_max & 4294967295) + 1):
        result_array_b[result_array_o + (ii - order_min)] = aa_b[aa_o + ii]
    return 0

def gsl_sf_mathieu_b_array(order_min, order_max, qq, work, result_array):
    result_array_b, result_array_o = result_array or _N
    even_order = work.even_order - 1 & 4294967295
    odd_order = work.odd_order
    extra_values = work.extra_values & 4294967295
    zz = work.zz
    zz_b, zz_o = zz or _N
    bb = work.bb
    bb_b, bb_o = bb or _N
    mat = _gsl_matrix_view()
    evec = _gsl_matrix_view()
    eval = _gsl_vector_view()
    wmat = work.wmat
    if (order_max & 18446744073709551615 > work.size or order_max <= order_min) or order_min < 0:
        gsl_error('invalid range [order_min,order_max]', 4)
        return 4
    for ii in range(even_order * even_order & 4294967295):
        zz_b[zz_o + ii] = 0.0
    for ii in range(even_order):
        for jj in range(even_order):
            if ii == jj:
                zz_b[zz_o + (ii * even_order + jj)] = float(4 * (ii + 1) * (ii + 1) & 4294967295)
            elif ii == jj + 1 & 4294967295 or ii + 1 & 4294967295 == jj:
                zz_b[zz_o + (ii * even_order + jj)] = qq
    mat = gsl_matrix_view_array(zz, even_order, even_order)
    eval = gsl_vector_subvector(work.eval, 0, even_order)
    evec = gsl_matrix_submatrix(work.evec, 0, 0, even_order, even_order)
    gsl_eigen_symmv(mat.matrix, eval.vector, evec.matrix, wmat)
    gsl_eigen_symmv_sort(eval.vector, evec.matrix, 0)
    bb_b[bb_o] = 0.0
    for ii in range(even_order - extra_values & 4294967295):
        bb_b[bb_o + 2 * (ii + 1)] = eval.vector.data[0][eval.vector.data[1] + ii * eval.vector.stride]
    for ii in range(odd_order * odd_order & 4294967295):
        zz_b[zz_o + ii] = 0.0
    for ii in range(odd_order):
        for jj in range(odd_order):
            if ii == jj:
                zz_b[zz_o + (ii * odd_order + jj)] = float((2 * ii + 1) * (2 * ii + 1) & 4294967295)
            elif ii == jj + 1 & 4294967295 or ii + 1 & 4294967295 == jj:
                zz_b[zz_o + (ii * odd_order + jj)] = qq
    zz_b[zz_o] -= qq
    mat = gsl_matrix_view_array(zz, odd_order, odd_order)
    eval = gsl_vector_subvector(work.eval, 0, odd_order)
    evec = gsl_matrix_submatrix(work.evec, 0, 0, odd_order, odd_order)
    gsl_eigen_symmv(mat.matrix, eval.vector, evec.matrix, wmat)
    gsl_eigen_symmv_sort(eval.vector, evec.matrix, 0)
    for ii in range(odd_order - extra_values & 4294967295):
        bb_b[bb_o + (2 * ii + 1)] = eval.vector.data[0][eval.vector.data[1] + ii * eval.vector.stride]
    for ii in range(order_min & 4294967295, (order_max & 4294967295) + 1):
        result_array_b[result_array_o + (ii - order_min)] = bb_b[bb_o + ii]
    return 0

def gsl_sf_mathieu_a(order, qq):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_a_e(order, qq, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_a_e(order, qq, &result)', status)
        return result.val
    return result.val

def gsl_sf_mathieu_b(order, qq):
    result = gsl_sf_result_struct()
    status = gsl_sf_mathieu_b_e(order, qq, result)
    if status != 0:
        gsl_error('gsl_sf_mathieu_b_e(order, qq, &result)', status)
        return result.val
    return result.val
from ..eigen.symmv import gsl_eigen_symmv
from ..eigen.sort import gsl_eigen_symmv_sort
from .._err import gsl_error
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.view import gsl_matrix_view_array
from ..vector.vector import gsl_vector_get
from ..vector.subvector import gsl_vector_subvector
