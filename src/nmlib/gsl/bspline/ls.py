"""Translated from bspline/ls.c of the GNU Scientific Library 2.9.
Copyright (C) 2018, 2019, 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _i32, _sqrt
from .._types import _gsl_vector_view

def gsl_bspline_lssolve(x, y, c, chisq, w):
    status = gsl_bspline_wlssolve(x, y, None, c, chisq, w)
    return status

def gsl_bspline_wlssolve(x, y, wts, c, chisq, w):
    N = x.size
    if y.size != N:
        gsl_error('x and y vectors have different lengths', 19)
        return 19
    elif wts is not None and wts.size != N:
        gsl_error('x and weight vectors have different lengths', 19)
        return 19
    elif c.size != w.ncontrol:
        gsl_error('coefficient vector does not match workspace', 19)
        return 19
    elif N < w.ncontrol:
        gsl_error('data vector has too few elements', 19)
        return 19
    else:
        XTy = gsl_vector_subvector(w.work, 0, w.ncontrol)
        ynorm2 = 0.0
        tmp = [0.0]
        status = gsl_bspline_lsnormal(x, y, wts, XTy.vector, w.XTX, w)
        if status:
            return status
        for i in range(N):
            yi = y.data[0][y.data[1] + i * y.stride]
            wi = wts.data[0][wts.data[1] + i * wts.stride] if wts is not None else 1.0
            ynorm2 += wi * yi * yi
        status = gsl_linalg_cholesky_band_decomp(w.XTX)
        if status:
            return status
        status = gsl_linalg_cholesky_band_solve(w.XTX, XTy.vector, c)
        if status:
            return status
        gsl_blas_ddot(c, XTy.vector, (tmp, 0))
        chisq[0][chisq[1]] = -2.0 * tmp[0]
        gsl_vector_memcpy(XTy.vector, c)
        cblas_dtbmv(102, 122, 112, 131, w.XTX.size1, _i32(w.XTX.size2 - 1), w.XTX.data, w.XTX.tda, XTy.vector.data, XTy.vector.stride)
        tmp[0] = gsl_blas_dnrm2(XTy.vector)
        chisq[0][chisq[1]] += tmp[0] * tmp[0] + ynorm2
        return 0

def gsl_bspline_lsnormal(x, y, wts, XTy, XTX, w):
    N = x.size
    if y.size != N:
        gsl_error('x and y vectors have different lengths', 19)
        return 19
    elif wts is not None and wts.size != N:
        gsl_error('x and weight vectors have different lengths', 19)
        return 19
    elif N < w.ncontrol:
        gsl_error('data vector has too few elements', 19)
        return 19
    elif XTX.size1 != w.ncontrol or XTX.size2 != w.spline_order:
        gsl_error('XTX matrix has wrong dimensions', 19)
        return 19
    elif XTy.size != w.ncontrol:
        gsl_error('XTy vector has wrong length', 19)
        return 19
    else:
        Yv = gsl_matrix_const_view_vector(y, N, 1)
        XTY = gsl_matrix_view_vector(XTy, w.ncontrol, 1)
        status = gsl_bspline_lsnormalm(x, Yv.matrix, wts, XTY.matrix, XTX, w)
        return status

def gsl_bspline_lsnormalm(x, Y, wts, XTY, XTX, w):
    N = x.size
    nrhs = Y.size2
    if Y.size1 != N:
        gsl_error('x must match Y size1', 19)
        return 19
    elif wts is not None and wts.size != N:
        gsl_error('x and weight vectors have different lengths', 19)
        return 19
    elif N < w.ncontrol:
        gsl_error('data vector has too few elements', 19)
        return 19
    elif XTX.size1 != w.ncontrol or XTX.size2 != w.spline_order:
        gsl_error('XTX matrix has wrong dimensions', 19)
        return 19
    elif XTY.size1 != w.ncontrol:
        gsl_error('XTY matrix has wrong size1', 19)
        return 19
    elif XTY.size2 != nrhs:
        gsl_error('XTY matrix has wrong size2', 19)
        return 19
    else:
        gsl_matrix_set_zero(XTX)
        gsl_matrix_set_zero(XTY)
        for i in range(N):
            xi = x.data[0][x.data[1] + i * x.stride]
            yi = gsl_matrix_const_row(Y, i)
            wi = wts.data[0][wts.data[1] + i * wts.stride] if wts is not None else 1.0
            istart = [0]
            status = gsl_bspline_basis(xi, w.B, (istart, 0), w)
            if status:
                return status
            for j in range(w.spline_order):
                Bj = w.B.data[0][w.B.data[1] + j * w.B.stride] * wi
                v = gsl_matrix_row(XTY, istart[0] + j)
                gsl_blas_daxpy(Bj, yi.vector, v.vector)
                for kk in range(j + 1):
                    Bkk = w.B.data[0][w.B.data[1] + kk * w.B.stride]
                    dptr = gsl_matrix_ptr(XTX, istart[0] + kk, j - kk & 18446744073709551615)
                    dptr[0][dptr[1]] += Bj * Bkk
        return 0

def gsl_bspline_plssolve(x, y, c, chisq, w):
    status = gsl_bspline_pwlssolve(x, y, None, c, chisq, w)
    return status

def gsl_bspline_pwlssolve(x, y, wts, c, chisq, w):
    N = x.size
    if y.size != N:
        gsl_error('x and y vectors have different lengths', 19)
        return 19
    elif wts is not None and wts.size != N:
        gsl_error('x and weight vectors have different lengths', 19)
        return 19
    elif c.size != w.ncontrol:
        gsl_error('coefficient vector does not match workspace', 19)
        return 19
    elif N < w.ncontrol:
        gsl_error('data vector has too few elements', 19)
        return 19
    else:
        ncontrol = w.ncontrol
        spline_order = w.spline_order
        ncoef = ncontrol - spline_order + 1 & 18446744073709551615
        R = gsl_matrix_submatrix(w.R, 0, 0, ncoef, ncoef)
        QTy = gsl_vector_subvector(c, 0, ncoef)
        rnorm = [0.0]
        gsl_bspline_plsqr(x, y, wts, R.matrix, QTy.vector, (rnorm, 0), w)
        gsl_blas_dtrsv(121, 111, 131, R.matrix, QTy.vector)
        chisq[0][chisq[1]] = rnorm[0] * rnorm[0]
        for i in range(ncoef, ncontrol):
            ci = c.data[0][c.data[1] + (i - ncoef & 18446744073709551615) * c.stride]
            gsl_vector_set(c, i, ci)
        return 0

def gsl_bspline_plsqr(x, y, wts, R, QTy, rnorm, w):
    N = x.size
    ncontrol = w.ncontrol
    spline_order = w.spline_order
    ncoef = ncontrol - spline_order + 1 & 18446744073709551615
    if y.size != N:
        gsl_error('x and y vectors have different lengths', 19)
        return 19
    elif wts is not None and wts.size != N:
        gsl_error('x and weight vectors have different lengths', 19)
        return 19
    elif R.size1 != R.size2:
        gsl_error('R matrix must be square', 20)
        return 20
    elif R.size1 != ncoef:
        gsl_error('R matrix does not match workspace', 19)
        return 19
    elif QTy.size != ncoef:
        gsl_error('QTy vector has wrong length', 19)
        return 19
    elif N < w.ncontrol:
        gsl_error('data vector has too few elements', 19)
        return 19
    elif w.nbreak < w.spline_order:
        gsl_error('number of breakpoints must be >= spline_order', 1)
        return 1
    else:
        work = gsl_vector_subvector(w.work, 0, ncoef)
        gsl_matrix_set_zero(R)
        gsl_vector_set_zero(QTy)
        rnorm[0][rnorm[1]] = 0.0
        for i in range(N):
            xi = x.data[0][x.data[1] + i * x.stride]
            yi = y.data[0][y.data[1] + i * y.stride]
            jstart = [0]
            v1 = _gsl_vector_view()
            v2 = _gsl_vector_view()
            gsl_bspline_basis(xi, w.B, (jstart, 0), w)
            if wts is not None:
                wi = wts.data[0][wts.data[1] + i * wts.stride]
                sqrt_wi = _sqrt(wi)
                gsl_vector_scale(w.B, sqrt_wi)
                yi *= sqrt_wi
            if jstart[0] >= ncoef:
                ncopy = 0
            elif jstart[0] + spline_order < ncoef:
                ncopy = spline_order
            else:
                ncopy = ncoef - jstart[0] & 18446744073709551615
            nwrap = spline_order - ncopy & 18446744073709551615
            if nwrap == 0:
                v1 = gsl_vector_subvector(work.vector, jstart[0], spline_order)
                gsl_vector_memcpy(v1.vector, w.B)
                j0 = jstart[0]
                j1 = jstart[0] + spline_order - 1 & 18446744073709551615
            else:
                gsl_vector_set_zero(work.vector)
                if ncopy > 0:
                    v1 = gsl_vector_subvector(w.B, 0, ncopy)
                    v2 = gsl_vector_subvector(work.vector, jstart[0], ncopy)
                    gsl_vector_memcpy(v2.vector, v1.vector)
                v1 = gsl_vector_subvector(w.B, ncopy, nwrap)
                v2 = gsl_vector_subvector(work.vector, 0, nwrap)
                gsl_vector_add(v2.vector, v1.vector)
                j0 = 0
                j1 = ncoef - 1 & 18446744073709551615
            for j in range(j0, j1 + 1):
                Rjj = gsl_matrix_ptr(R, j, j)
                Aj = gsl_vector_ptr(work.vector, j)
                QTyj_ptr = gsl_vector_ptr(QTy, j)
                QTyj = QTyj_ptr[0][QTyj_ptr[1]]
                c = [0.0]
                s = [0.0]
                gsl_blas_drotg(Rjj, Aj, (c, 0), (s, 0))
                if j < j1:
                    v1 = gsl_matrix_subrow(R, j, j + 1, j1 - j & 18446744073709551615)
                    v2 = gsl_vector_subvector(work.vector, j + 1, j1 - j & 18446744073709551615)
                    gsl_blas_drot(v1.vector, v2.vector, c[0], s[0])
                QTyj_ptr[0][QTyj_ptr[1]] = c[0] * QTyj + s[0] * yi
                yi = -s[0] * QTyj + c[0] * yi
            rnorm[0][rnorm[1]] = gsl_hypot(rnorm[0][rnorm[1]], yi)
        return 0

def gsl_bspline_residuals(x, y, c, r, w):
    N = x.size
    if N != y.size:
        gsl_error('x and y vectors must be same size', 19)
        return 19
    elif c.size != w.ncontrol:
        gsl_error('coefficient vector does not match workspace', 19)
        return 19
    elif N != r.size:
        gsl_error('right hand side vector does not match residual vector', 19)
        return 19
    else:
        for i in range(N):
            xi = x.data[0][x.data[1] + i * x.stride]
            yi = y.data[0][y.data[1] + i * y.stride]
            result = [0.0]
            status = gsl_bspline_calc(xi, c, (result, 0), w)
            if status:
                return status
            gsl_vector_set(r, i, yi - result[0])
        return 0

def gsl_bspline_covariance(XTX, cov, w):
    if XTX.size1 != w.ncontrol or XTX.size2 != w.spline_order:
        gsl_error('XTX matrix has wrong dimensions', 19)
        return 19
    elif cov.size1 != cov.size2:
        gsl_error('covariance matrix must be square', 20)
        return 20
    elif cov.size1 != w.ncontrol:
        gsl_error('covariance matrix does not match workspace', 19)
        return 19
    else:
        status = gsl_linalg_cholesky_band_invert(XTX, cov)
        return status

def gsl_bspline_err(x, nderiv, cov, err, w):
    if cov.size1 != cov.size2:
        gsl_error('covariance matrix must be square', 20)
        return 20
    elif cov.size1 != w.ncontrol:
        gsl_error('covariance matrix does not match workspace', 19)
        return 19
    elif nderiv >= w.spline_order:
        err[0][err[1]] = 0.0
        return 0
    else:
        k = w.spline_order
        B = gsl_matrix_const_column(w.dB, nderiv)
        istart = [0]
        status = gsl_bspline_basis_deriv(x, nderiv, w.dB, (istart, 0), w)
        if status:
            return status
        C = gsl_matrix_const_submatrix(cov, istart[0], istart[0], k, k)
        tmp = w.B
        gsl_blas_dsymv(122, 1.0, C.matrix, B.vector, 0.0, tmp)
        gsl_blas_ddot(B.vector, tmp, err)
        err[0][err[1]] = _sqrt(err[0][err[1]])
        return 0

def gsl_bspline_rcond(XTX, rcond, w):
    if XTX.size1 != w.ncontrol or XTX.size2 != w.spline_order:
        gsl_error('XTX matrix has wrong dimensions', 19)
        return 19
    else:
        status = gsl_linalg_cholesky_band_rcond(XTX, rcond, w.work)
        if status:
            return status
        return 0
from ..cblas.dtbmv import cblas_dtbmv
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_drot, gsl_blas_drotg, gsl_blas_dsymv, gsl_blas_dtrsv
from ..bspline.eval import gsl_bspline_basis, gsl_bspline_basis_deriv, gsl_bspline_calc
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.cholesky_band import gsl_linalg_cholesky_band_decomp, gsl_linalg_cholesky_band_invert, gsl_linalg_cholesky_band_rcond, gsl_linalg_cholesky_band_solve
from ..matrix.rowcol import gsl_matrix_const_column, gsl_matrix_const_row, gsl_matrix_row, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.view import gsl_matrix_const_view_vector, gsl_matrix_view_vector
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.init import gsl_matrix_set_zero
from ..vector.oper import gsl_vector_add, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_zero
from ..vector.subvector import gsl_vector_subvector
