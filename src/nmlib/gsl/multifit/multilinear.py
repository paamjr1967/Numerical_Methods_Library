"""Translated from multifit/multilinear.c of the GNU Scientific Library 2.9.
Copyright (C) 2000, 2007, 2010 Brian Gough
Copyright (C) 2013, 2015 Patrick Alken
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

def gsl_multifit_linear(X, y, c, cov, chisq, work):
    rank = [0]
    status = gsl_multifit_linear_tsvd(X, y, 2.220446049250313e-16, c, cov, chisq, (rank, 0), work)
    return status

def gsl_multifit_linear_tsvd(X, y, tol, c, cov, chisq, rank, work):
    n = X.size1
    p = X.size2
    if y.size != n:
        gsl_error('number of observations in y does not match matrix', 19)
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
        status = gsl_multifit_linear_bsvd(X, work)
        if status:
            return status
        status = multifit_linear_solve(X, y, tol, -1.0, rank, c, (rnorm, 0), (snorm, 0), work)
        chisq[0][chisq[1]] = rnorm[0] * rnorm[0]
        r2 = rnorm[0] * rnorm[0]
        s2 = _fdiv(r2, float(n - rank[0][rank[1]] & 18446744073709551615))
        QSI = gsl_matrix_submatrix(work.QSI, 0, 0, p, p)
        D = gsl_vector_subvector(work.D, 0, p)
        for i in range(p):
            row_i = gsl_matrix_row(QSI.matrix, i)
            d_i = D.vector.data[0][D.vector.data[1] + i * D.vector.stride]
            for j in range(i, p):
                row_j = gsl_matrix_row(QSI.matrix, j)
                d_j = D.vector.data[0][D.vector.data[1] + j * D.vector.stride]
                s = [0.0]
                gsl_blas_ddot(row_i.vector, row_j.vector, (s, 0))
                gsl_matrix_set(cov, i, j, _fdiv(s[0] * s2, d_i * d_j))
                gsl_matrix_set(cov, j, i, _fdiv(s[0] * s2, d_i * d_j))
        return status

def gsl_multifit_linear_svd(X, work):
    status = multifit_linear_svd(X, 0, work)
    return status

def gsl_multifit_linear_bsvd(X, work):
    status = multifit_linear_svd(X, 1, work)
    return status

def gsl_multifit_linear_rank(tol, work):
    s0 = work.S.data[0][work.S.data[1] + 0 * work.S.stride]
    rank = 0
    for j in range(work.p):
        sj = work.S.data[0][work.S.data[1] + j * work.S.stride]
        if sj > tol * s0:
            rank += 1
    return rank

def gsl_multifit_linear_est(x, c, cov, y, y_err):
    if x.size != c.size:
        gsl_error('number of parameters c does not match number of observations x', 19)
        return 19
    elif cov.size1 != cov.size2:
        gsl_error('covariance matrix is not square', 20)
        return 20
    elif c.size != cov.size1:
        gsl_error('number of parameters c does not match size of covariance matrix cov', 19)
        return 19
    else:
        var = 0.0
        gsl_blas_ddot(x, c, y)
        for i in range(x.size):
            xi = x.data[0][x.data[1] + i * x.stride]
            var += xi * xi * cov.data[0][cov.data[1] + i * cov.tda + i]
            for j in range(i):
                xj = x.data[0][x.data[1] + j * x.stride]
                var += 2.0 * xi * xj * cov.data[0][cov.data[1] + i * cov.tda + j]
        y_err[0][y_err[1]] = _sqrt(var)
        return 0

def gsl_multifit_linear_rcond(w):
    return w.rcond

def gsl_multifit_linear_residuals(X, y, c, r):
    if X.size1 != y.size:
        gsl_error('number of observations in y does not match rows of matrix X', 19)
        return 19
    elif X.size2 != c.size:
        gsl_error('number of parameters c does not match columns of matrix X', 19)
        return 19
    elif y.size != r.size:
        gsl_error('number of observations in y does not match number of residuals', 19)
        return 19
    else:
        gsl_vector_memcpy(r, y)
        gsl_blas_dgemv(111, -1.0, X, c, 1.0, r)
        return 0

def multifit_linear_svd(X, balance, work):
    n = X.size1
    p = X.size2
    if n > work.nmax or p > work.pmax:
        gsl_error('observation matrix larger than workspace', 19)
        return 19
    else:
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        Q = gsl_matrix_submatrix(work.Q, 0, 0, p, p)
        QSI = gsl_matrix_submatrix(work.QSI, 0, 0, p, p)
        S = gsl_vector_subvector(work.S, 0, p)
        xt = gsl_vector_subvector(work.xt, 0, p)
        D = gsl_vector_subvector(work.D, 0, p)
        gsl_matrix_memcpy(A.matrix, X)
        if balance:
            gsl_linalg_balance_columns(A.matrix, D.vector)
        else:
            gsl_vector_set_all(D.vector, 1.0)
        gsl_linalg_SV_decomp_mod(A.matrix, QSI.matrix, Q.matrix, S.vector, xt.vector)
        smin = [0.0]
        smax = [0.0]
        gsl_vector_minmax(S.vector, (smin, 0), (smax, 0))
        work.rcond = smin[0] / smax[0] if smax[0] else _fdiv(smin[0], smax[0])
        work.n = n
        work.p = p
        return 0
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..linalg.svd import gsl_linalg_SV_decomp_mod
from ..linalg.balance import gsl_linalg_balance_columns
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_row
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.oper import gsl_vector_div, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.minmax import gsl_vector_minmax
from ..vector.init import gsl_vector_set_all
from ..vector.subvector import gsl_vector_subvector
