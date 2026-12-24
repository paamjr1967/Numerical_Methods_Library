"""Translated from multifit/multiwlinear.c of the GNU Scientific Library 2.9.
Copyright (C) 2015 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def multifit_linear_solve(X, y, tol, lambda_, rank, c, rnorm, snorm, work):
    n = X.size1
    p = X.size2
    if n != work.n or p != work.p:
        gsl_error('observation matrix does not match workspace', 19)
        return 19
    elif n != y.size:
        gsl_error('number of observations in y does not match matrix', 19)
        return 19
    elif p != c.size:
        gsl_error('number of parameters c does not match matrix', 19)
        return 19
    elif tol <= 0.0:
        gsl_error('tolerance must be positive', 4)
        return 4
    else:
        lambda_sq = lambda_ * lambda_
        rho_ls = 0.0
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        Q = gsl_matrix_submatrix(work.Q, 0, 0, p, p)
        S = gsl_vector_subvector(work.S, 0, p)
        QSI = gsl_matrix_submatrix(work.QSI, 0, 0, p, p)
        xt = gsl_vector_subvector(work.xt, 0, p)
        D = gsl_vector_subvector(work.D, 0, p)
        t = gsl_vector_subvector(work.t, 0, n)
        gsl_blas_dgemv(112, 1.0, A.matrix, y, 0.0, xt.vector)
        if n > p:
            gsl_vector_memcpy(t.vector, y)
            gsl_blas_dgemv(111, -1.0, A.matrix, xt.vector, 1.0, t.vector)
            rho_ls = gsl_blas_dnrm2(t.vector)
        if lambda_ > 0.0:
            for j in range(p):
                sj = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                f = _fdiv(sj * sj, sj * sj + lambda_sq)
                ptr = gsl_vector_ptr(xt.vector, j)
                gsl_vector_set(D.vector, j, (1.0 - f) * ptr[0][ptr[1]])
                ptr[0][ptr[1]] *= _fdiv(sj, sj * sj + lambda_sq)
            gsl_blas_dgemv(111, 1.0, Q.matrix, xt.vector, 0.0, c)
            snorm[0][snorm[1]] = gsl_blas_dnrm2(c)
            rnorm[0][rnorm[1]] = gsl_blas_dnrm2(D.vector)
            if n > p:
                rnorm[0][rnorm[1]] = _sqrt(rnorm[0][rnorm[1]] * rnorm[0][rnorm[1]] + rho_ls * rho_ls)
            gsl_vector_set_all(D.vector, 1.0)
        else:
            gsl_matrix_memcpy(QSI.matrix, Q.matrix)
            s0 = S.vector.data[0][S.vector.data[1] + 0 * S.vector.stride]
            p_eff = 0
            for j in range(p):
                column = gsl_matrix_column(QSI.matrix, j)
                sj = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                if sj <= tol * s0:
                    alpha = 0.0
                else:
                    alpha = 1.0 / sj if sj else _fdiv(1.0, sj)
                    p_eff += 1
                gsl_vector_scale(column.vector, alpha)
            rank[0][rank[1]] = p_eff
            gsl_blas_dgemv(111, 1.0, QSI.matrix, xt.vector, 0.0, c)
            gsl_vector_div(c, D.vector)
            snorm[0][snorm[1]] = gsl_blas_dnrm2(c)
            rnorm[0][rnorm[1]] = rho_ls
        return 0

def gsl_multifit_wlinear(X, w, y, c, cov, chisq, work):
    rank = [0]
    status = gsl_multifit_wlinear_tsvd(X, w, y, 2.220446049250313e-16, c, cov, chisq, (rank, 0), work)
    return status

def gsl_multifit_wlinear_tsvd(X, w, y, tol, c, cov, chisq, rank, work):
    n = X.size1
    p = X.size2
    if y.size != n:
        gsl_error('number of observations in y does not match matrix', 19)
        return 19
    elif w.size != n:
        gsl_error('number of weights in w does not match matrix', 19)
        return 19
    elif p != c.size:
        gsl_error('number of parameters c does not match matrix', 19)
        return 19
    elif tol <= 0.0:
        gsl_error('tolerance must be positive', 4)
        return 4
    else:
        rnorm = [0.0]
        snorm = [0.0]
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        b = gsl_vector_subvector(work.t, 0, n)
        status = gsl_multifit_linear_applyW(X, w, y, A.matrix, b.vector)
        if status:
            return status
        status = gsl_multifit_linear_bsvd(A.matrix, work)
        if status:
            return status
        status = multifit_linear_solve(X, b.vector, tol, 0.0, rank, c, (rnorm, 0), (snorm, 0), work)
        if status:
            return status
        chisq[0][chisq[1]] = rnorm[0] * rnorm[0]
        p_1 = X.size2
        QSI = gsl_matrix_submatrix(work.QSI, 0, 0, p_1, p_1)
        D = gsl_vector_subvector(work.D, 0, p_1)
        for i in range(p_1):
            row_i = gsl_matrix_row(QSI.matrix, i)
            d_i = D.vector.data[0][D.vector.data[1] + i * D.vector.stride]
            for j in range(i, p_1):
                row_j = gsl_matrix_row(QSI.matrix, j)
                d_j = D.vector.data[0][D.vector.data[1] + j * D.vector.stride]
                s = [0.0]
                gsl_blas_ddot(row_i.vector, row_j.vector, (s, 0))
                gsl_matrix_set(cov, i, j, _fdiv(s[0], d_i * d_j))
                gsl_matrix_set(cov, j, i, _fdiv(s[0], d_i * d_j))
    return 0

def gsl_multifit_wlinear_svd(X, w, y, tol, rank, c, cov, chisq, work):
    status = gsl_multifit_wlinear_tsvd(X, w, y, tol, c, cov, chisq, rank, work)
    return status

def gsl_multifit_wlinear_usvd(X, w, y, tol, rank, c, cov, chisq, work):
    status = gsl_multifit_wlinear_tsvd(X, w, y, tol, c, cov, chisq, rank, work)
    return status
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_row
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.matrix import gsl_matrix_set
from ..matrix.submatrix import gsl_matrix_submatrix
from ..multifit.multireg import gsl_multifit_linear_applyW
from ..multifit.multilinear import gsl_multifit_linear_bsvd
from ..vector.oper import gsl_vector_div, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all
from ..vector.subvector import gsl_vector_subvector
