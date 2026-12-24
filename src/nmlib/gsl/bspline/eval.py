"""Translated from bspline/eval.c of the GNU Scientific Library 2.9.
Copyright (C) 2018, 2019, 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _i32

def gsl_bspline_calc(x, c, result, w):
    status = gsl_bspline_calc_deriv(x, c, 0, result, w)
    return status

def gsl_bspline_calc_deriv(x, c, nderiv, result, w):
    if c.size != w.ncontrol:
        gsl_error('coefficient vector does not match workspace', 19)
        return 19
    elif nderiv >= w.spline_order:
        result[0][result[1]] = 0.0
        return 0
    else:
        t0 = w.knots.data[0][w.knots.data[1] + 0 * w.knots.stride]
        t1 = w.knots.data[0][w.knots.data[1] + (w.knots.size - 1 & 18446744073709551615) * w.knots.stride]
        coef = w.B.data
        coef_b, coef_o = coef or _N
        deriv_result = w.dB.data
        if x < t0 or x > t1:
            fac = 1.0
            t = t0 if x < t0 else t1
            h = x - t
            for i in range(w.spline_order):
                status = bspline_pppack_bvalue(t, c, i, (coef_b, coef_o + i), w)
                if status:
                    return status
                coef_b[coef_o + i] *= fac
                fac = _fdiv(fac, i + 1.0)
            gsl_poly_eval_derivs(coef, w.spline_order, h, deriv_result, nderiv + 1)
            result[0][result[1]] = deriv_result[0][deriv_result[1] + nderiv]
        else:
            status = bspline_pppack_bvalue(x, c, nderiv, result, w)
            if status:
                return status
        return 0

def gsl_bspline_vector_calc(x, c, result, w):
    status = gsl_bspline_vector_calc_deriv(x, c, 0, result, w)
    return status

def gsl_bspline_vector_calc_deriv(x, c, nderiv, result, w):
    if c.size1 != result.size:
        gsl_error('coefficient matrix does not match result vector', 19)
        return 19
    elif c.size2 != w.ncontrol:
        gsl_error('coefficient matrix does not match workspace', 19)
        return 19
    elif nderiv >= w.spline_order:
        gsl_vector_set_zero(result)
        return 0
    else:
        for i in range(c.size1):
            coef = gsl_matrix_const_row(c, i)
            resulti = gsl_vector_ptr(result, i)
            status = gsl_bspline_calc_deriv(x, coef.vector, nderiv, resulti, w)
            if status:
                return status
        return 0

def gsl_bspline_eval_basis(x, B, w):
    if B.size != w.ncontrol:
        gsl_error('size of B does not match workspace', 19)
        return 19
    else:
        k = w.spline_order
        istart = [0]
        error = gsl_bspline_basis(x, w.B, (istart, 0), w)
        if error:
            return error
        i = 0
        while i < istart[0]:
            gsl_vector_set(B, i, 0.0)
            i += 1
        i = istart[0]
        while i < istart[0] + k:
            gsl_vector_set(B, i, w.B.data[0][w.B.data[1] + (i - istart[0] & 18446744073709551615) * w.B.stride])
            i += 1
        for i in range(istart[0] + k, w.ncontrol):
            gsl_vector_set(B, i, 0.0)
        return 0

def gsl_bspline_basis(x, Bk, istart, w):
    if Bk.size != w.spline_order:
        gsl_error('Bk vector length does not match spline order', 19)
        return 19
    else:
        left = [0]
        j = [0]
        flag = [0]
        error = 0
        left[0] = gsl_bspline_find_interval(x, (flag, 0), w)
        error = bspline_process_interval_for_eval(x, (left, 0), flag[0], w)
        if error:
            return error
        bspline_pppack_bsplvb(w.knots, w.spline_order, 1, x, left[0], (j, 0), w.deltal, w.deltar, Bk)
        if left[0] >= w.ncontrol:
            left[0] = w.ncontrol - 1 & 18446744073709551615
        istart[0][istart[1]] = left[0] - w.spline_order + 1 & 18446744073709551615
        return 0

def gsl_bspline_eval_deriv_basis(x, nderiv, dB, w):
    if dB.size1 != w.ncontrol:
        gsl_error('dB matrix first dimension does not match workspace', 19)
        return 19
    elif dB.size2 < nderiv + 1:
        gsl_error('dB matrix second dimension must be at least length nderiv+1', 19)
        return 19
    else:
        k = w.spline_order
        istart = [0]
        error = gsl_bspline_basis_deriv(x, nderiv, w.dB, (istart, 0), w)
        if error:
            return error
        for j in range(nderiv + 1):
            i = 0
            while i < istart[0]:
                gsl_matrix_set(dB, i, j, 0.0)
                i += 1
            i = istart[0]
            while i < istart[0] + k:
                gsl_matrix_set(dB, i, j, w.dB.data[0][w.dB.data[1] + (i - istart[0] & 18446744073709551615) * w.dB.tda + j])
                i += 1
            for i in range(istart[0] + k, w.ncontrol):
                gsl_matrix_set(dB, i, j, 0.0)
        return 0

def gsl_bspline_basis_deriv(x, nderiv, dB, istart, w):
    if dB.size1 != w.spline_order:
        gsl_error('dB matrix first dimension does not match workspace', 19)
        return 19
    elif dB.size2 < nderiv + 1:
        gsl_error('dB matrix second dimension must be at least length nderiv+1', 19)
        return 19
    else:
        left = [0]
        flag = [0]
        error = 0
        if nderiv == 0:
            B = gsl_matrix_column(dB, 0)
            return gsl_bspline_basis(x, B.vector, istart, w)
        left[0] = gsl_bspline_find_interval(x, (flag, 0), w)
        error = bspline_process_interval_for_eval(x, (left, 0), flag[0], w)
        if error:
            return error
        istart[0][istart[1]] = left[0] - w.spline_order + 1 & 18446744073709551615
        bspline_pppack_bsplvd(w.knots, w.spline_order, x, left[0], w.deltal, w.deltar, w.A, dB, nderiv)
        if dB.size2 > w.spline_order:
            m = gsl_matrix_submatrix(dB, 0, w.spline_order, w.spline_order, dB.size2 - w.spline_order & 18446744073709551615)
            gsl_matrix_set_zero(m.matrix)
        return 0

def bspline_process_interval_for_eval(x, i, flag, w):
    if flag == -1:
        gsl_error('x outside of knot interval', 4)
        return 4
    elif flag == 1:
        if x <= w.knots.data[0][w.knots.data[1] + i[0][i[1]] * w.knots.stride] + 2.220446049250313e-16:
            i[0][i[1]] = i[0][i[1]] - 1 & 18446744073709551615
        else:
            gsl_error('x outside of knot interval', 4)
            return 4
    ki = w.knots.data[0][w.knots.data[1] + i[0][i[1]] * w.knots.stride]
    kip1 = w.knots.data[0][w.knots.data[1] + (i[0][i[1]] + 1) * w.knots.stride]
    if not (w.spline_order == 1 and w.ncontrol == 1) and ki == kip1:
        gsl_error('knot(i) = knot(i+1) will result in division by zero', 4)
        return 4
    return 0

def bspline_pppack_bsplvb(t, jhigh, index, x, left, j, deltal, deltar, biatx):
    if index == 1:
        j[0][j[1]] = 0
        gsl_vector_set(biatx, 0, 1.0)
    while j[0][j[1]] < jhigh - 1 & 18446744073709551615:
        gsl_vector_set(deltar, j[0][j[1]], t.data[0][t.data[1] + (left + j[0][j[1]] + 1) * t.stride] - x)
        gsl_vector_set(deltal, j[0][j[1]], x - t.data[0][t.data[1] + (left - j[0][j[1]] & 18446744073709551615) * t.stride])
        saved = 0.0
        i = 0
        while i <= j[0][j[1]]:
            term = _fdiv(biatx.data[0][biatx.data[1] + i * biatx.stride], deltar.data[0][deltar.data[1] + i * deltar.stride] + deltal.data[0][deltal.data[1] + (j[0][j[1]] - i & 18446744073709551615) * deltal.stride])
            gsl_vector_set(biatx, i, saved + deltar.data[0][deltar.data[1] + i * deltar.stride] * term)
            saved = deltal.data[0][deltal.data[1] + (j[0][j[1]] - i & 18446744073709551615) * deltal.stride] * term
            i += 1
        gsl_vector_set(biatx, j[0][j[1]] + 1, saved)
        j[0][j[1]] = j[0][j[1]] + 1
    return

def bspline_pppack_bsplvd(t, k, x, left, deltal, deltar, a, dbiatx, nderiv):
    bsplvb_j = [0]
    dbcol = gsl_matrix_column(dbiatx, 0)
    mhigh = nderiv if nderiv < k - 1 & 18446744073709551615 else k - 1 & 18446744073709551615
    bspline_pppack_bsplvb(t, k - mhigh & 18446744073709551615, 1, x, left, (bsplvb_j, 0), deltal, deltar, dbcol.vector)
    if mhigh > 0:
        ideriv = mhigh
        for m in range(1, mhigh + 1):
            j = ideriv
            jp1mid = 0
            while j < k:
                gsl_matrix_set(dbiatx, j, ideriv, dbiatx.data[0][dbiatx.data[1] + jp1mid * dbiatx.tda + 0])
                j += 1
                jp1mid += 1
            ideriv -= 1
            bspline_pppack_bsplvb(t, k - ideriv & 18446744073709551615, 2, x, left, (bsplvb_j, 0), deltal, deltar, dbcol.vector)
        jlow = 0
        for i in range(k):
            for j in range(jlow, k):
                gsl_matrix_set(a, j, i, 0.0)
            jlow = i
            gsl_matrix_set(a, i, i, 1.0)
        else:
            i = max(0, k)
        for m in range(1, mhigh + 1):
            kmm = _i32(k - m)
            fkmm = float(kmm)
            il = left
            i = _i32(k - 1)
            for ldummy in range(kmm):
                factor = _fdiv(fkmm, t.data[0][t.data[1] + (il + kmm) * t.stride] - t.data[0][t.data[1] + il * t.stride])
                for j in range(i + 1):
                    gsl_matrix_set(a, i, j, factor * (a.data[0][a.data[1] + i * a.tda + j] - a.data[0][a.data[1] + (i - 1) * a.tda + j]))
                il -= 1
                i -= 1
            for i in range(k):
                sum = 0.0
                jlow = i if i > m else m
                for j in range(jlow, k):
                    sum += a.data[0][a.data[1] + j * a.tda + i] * dbiatx.data[0][dbiatx.data[1] + j * dbiatx.tda + m]
                gsl_matrix_set(dbiatx, i, m, sum)
            else:
                i = max(0, k)
    return

def bspline_pppack_bvalue(x, c, nderiv, result, w):
    n = w.ncontrol
    k = w.spline_order
    km1 = k - 1
    a = gsl_matrix_row(w.A, 0)
    flag = [0]
    result[0][result[1]] = 0.0
    if nderiv >= w.spline_order:
        return 0
    i = gsl_bspline_find_interval(x, (flag, 0), w)
    if flag[0] != 0:
        return 0
    if k == 1:
        result[0][result[1]] = c.data[0][c.data[1] + i * c.stride]
        return 0
    imk = i - k + 1
    if imk < 0:
        jcmin = -imk
        for j in range(i + 1):
            gsl_vector_set(w.deltal, j, x - w.knots.data[0][w.knots.data[1] + (i - j) * w.knots.stride])
        for j in range(i, km1):
            gsl_vector_set(a.vector, k - j - 2, 0.0)
            gsl_vector_set(w.deltal, j, w.deltal.data[0][w.deltal.data[1] + i * w.deltal.stride])
    else:
        jcmin = 0
        for j in range(km1):
            gsl_vector_set(w.deltal, j, x - w.knots.data[0][w.knots.data[1] + (i - j) * w.knots.stride])
    nmi = n - i - 1
    if nmi < 0:
        jcmax = k + nmi - 1
        for j in range(jcmax + 1):
            gsl_vector_set(w.deltar, j, w.knots.data[0][w.knots.data[1] + (i + j + 1) * w.knots.stride] - x)
        for j in range(jcmax, km1):
            gsl_vector_set(a.vector, j + 1, 0.0)
            gsl_vector_set(w.deltar, j, w.deltar.data[0][w.deltar.data[1] + jcmax * w.deltar.stride])
    else:
        jcmax = km1
        for j in range(km1):
            gsl_vector_set(w.deltar, j, w.knots.data[0][w.knots.data[1] + (i + j + 1) * w.knots.stride] - x)
    for j in range(jcmin, jcmax + 1):
        gsl_vector_set(a.vector, j, c.data[0][c.data[1] + (imk + j) * c.stride])
    if nderiv != 0:
        for j in range(nderiv):
            kmj = k - j - 1
            ilo = kmj - 1
            for jj in range(kmj):
                ajj = a.vector.data[0][a.vector.data[1] + jj * a.vector.stride]
                ajjp1 = a.vector.data[0][a.vector.data[1] + (jj + 1) * a.vector.stride]
                dl = w.deltal.data[0][w.deltal.data[1] + ilo * w.deltal.stride]
                dr = w.deltar.data[0][w.deltar.data[1] + jj * w.deltar.stride]
                gsl_vector_set(a.vector, jj, _fdiv(ajjp1 - ajj, dl + dr) * kmj)
                ilo -= 1
    if nderiv != km1 & 18446744073709551615:
        for j in range(nderiv, km1):
            kmj = k - j - 1
            ilo = kmj - 1
            for jj in range(kmj):
                ajj = a.vector.data[0][a.vector.data[1] + jj * a.vector.stride]
                ajjp1 = a.vector.data[0][a.vector.data[1] + (jj + 1) * a.vector.stride]
                dl = w.deltal.data[0][w.deltal.data[1] + ilo * w.deltal.stride]
                dr = w.deltar.data[0][w.deltar.data[1] + jj * w.deltar.stride]
                gsl_vector_set(a.vector, jj, _fdiv(ajjp1 * dl + ajj * dr, dl + dr))
                ilo -= 1
    result[0][result[1]] = a.vector.data[0][a.vector.data[1] + 0 * a.vector.stride]
    return 0
from ..bspline.inline import gsl_bspline_find_interval
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_row, gsl_matrix_row
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_zero
from ..matrix.submatrix import gsl_matrix_submatrix
from ..poly.deriv import gsl_poly_eval_derivs
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.init import gsl_vector_set_zero
