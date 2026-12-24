"""Translated from linalg/qrpt.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _int, _log, _pow, _sqrt

def apply_givens_qr(M, N, Q, R, i, j, c, s):
    for k in range(M):
        qki = Q.data[0][Q.data[1] + k * Q.tda + i]
        qkj = Q.data[0][Q.data[1] + k * Q.tda + j]
        gsl_matrix_set(Q, k, i, qki * c - qkj * s)
        gsl_matrix_set(Q, k, j, qki * s + qkj * c)
    for k in range(i if i < j else j, N):
        rik = R.data[0][R.data[1] + i * R.tda + k]
        rjk = R.data[0][R.data[1] + j * R.tda + k]
        gsl_matrix_set(R, i, k, c * rik - s * rjk)
        gsl_matrix_set(R, j, k, s * rik + c * rjk)

def apply_givens_lq(M, N, Q, L, i, j, c, s):
    for k in range(M):
        qik = Q.data[0][Q.data[1] + i * Q.tda + k]
        qjk = Q.data[0][Q.data[1] + j * Q.tda + k]
        gsl_matrix_set(Q, i, k, qik * c - qjk * s)
        gsl_matrix_set(Q, j, k, qik * s + qjk * c)
    for k in range(i if i < j else j, N):
        lki = L.data[0][L.data[1] + k * L.tda + i]
        lkj = L.data[0][L.data[1] + k * L.tda + j]
        gsl_matrix_set(L, k, i, c * lki - s * lkj)
        gsl_matrix_set(L, k, j, s * lki + c * lkj)

def gsl_linalg_QRPT_decomp(A, tau, p, signum, norm):
    M = A.size1
    N = A.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif p.size != N:
        gsl_error('permutation size must be N', 19)
        return 19
    elif norm.size != N:
        gsl_error('norm size must be N', 19)
        return 19
    else:
        signum[0][signum[1]] = 1
        gsl_permutation_init(p)
        for i in range(N):
            c = gsl_matrix_column(A, i)
            x = gsl_blas_dnrm2(c.vector)
            gsl_vector_set(norm, i, x)
        for i in range(M if M < N else N):
            max_norm = norm.data[0][norm.data[1] + i * norm.stride]
            kmax = i
            for j in range(i + 1, N):
                x = norm.data[0][norm.data[1] + j * norm.stride]
                if x > max_norm:
                    max_norm = x
                    kmax = j
            if kmax != i:
                gsl_matrix_swap_columns(A, i, kmax)
                gsl_permutation_swap(p, i, kmax)
                gsl_vector_swap_elements(norm, i, kmax)
                signum[0][signum[1]] = -signum[0][signum[1]]
            c_full = gsl_matrix_column(A, i)
            c = gsl_vector_subvector(c_full.vector, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(c.vector)
            gsl_vector_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_submatrix(A, i, i + 1, M - i & 18446744073709551615, N - (i + 1) & 18446744073709551615)
                gsl_linalg_householder_hm(tau_i, c.vector, m.matrix)
            if i + 1 < M:
                for j in range(i + 1, N):
                    x = norm.data[0][norm.data[1] + j * norm.stride]
                    if x > 0.0:
                        y = 0.0
                        temp = A.data[0][A.data[1] + i * A.tda + j] / x if x else _fdiv(A.data[0][A.data[1] + i * A.tda + j], x)
                        if abs(temp) >= 1.0:
                            y = 0.0
                        else:
                            y = x * _sqrt(1.0 - temp * temp)
                        if abs(y / x if x else _fdiv(y, x)) < _sqrt(20.0) * 1.4901161193847656e-08:
                            c_full = gsl_matrix_column(A, j)
                            c = gsl_vector_subvector(c_full.vector, i + 1, M - (i + 1) & 18446744073709551615)
                            y = gsl_blas_dnrm2(c.vector)
                        gsl_vector_set(norm, j, y)
        return 0

def gsl_linalg_QRPT_decomp2(A, q, r, tau, p, signum, norm):
    M = A.size1
    N = A.size2
    if q.size1 != M or q.size2 != M:
        gsl_error('q must be M x M', 19)
        return 19
    elif r.size1 != M or r.size2 != N:
        gsl_error('r must be M x N', 19)
        return 19
    elif tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif p.size != N:
        gsl_error('permutation size must be N', 19)
        return 19
    elif norm.size != N:
        gsl_error('norm size must be N', 19)
        return 19
    gsl_matrix_memcpy(r, A)
    gsl_linalg_QRPT_decomp(r, tau, p, signum, norm)
    gsl_linalg_QR_unpack(r, tau, q, r)
    return 0

def gsl_linalg_QRPT_solve(QR, tau, p, b, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif QR.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif QR.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_linalg_QRPT_svx(QR, tau, p, x)
        return 0

def gsl_linalg_QRPT_svx(QR, tau, p, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif QR.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_linalg_QR_QTvec(QR, tau, x)
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_QRPT_lssolve(QR, tau, p, b, x, residual):
    N = QR.size2
    status = gsl_linalg_QRPT_lssolve2(QR, tau, p, b, N, x, residual)
    return status

def gsl_linalg_QRPT_lssolve2(QR, tau, p, b, rank, x, residual):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('QR matrix must have M>=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif rank == 0 or rank > N:
        gsl_error('rank must have 0 < rank <= N', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    else:
        R11 = gsl_matrix_const_submatrix(QR, 0, 0, rank, rank)
        QTb1 = gsl_vector_subvector(residual, 0, rank)
        x1 = gsl_vector_subvector(x, 0, rank)
        gsl_vector_memcpy(residual, b)
        gsl_linalg_QR_QTvec(QR, tau, residual)
        gsl_vector_memcpy(x1.vector, QTb1.vector)
        gsl_blas_dtrsv(121, 111, 131, R11.matrix, x1.vector)
        for i in range(rank, N):
            gsl_vector_set(x, i, 0.0)
        gsl_permute_vector_inverse(p, x)
        gsl_vector_set_zero(QTb1.vector)
        gsl_linalg_QR_Qvec(QR, tau, residual)
        return 0

def gsl_linalg_QRPT_QRsolve(Q, R, p, b, x):
    if Q.size1 != Q.size2 or R.size1 != R.size2:
        return 20
    elif (Q.size1 != p.size or Q.size1 != R.size1) or Q.size1 != b.size:
        return 19
    else:
        gsl_blas_dgemv(112, 1.0, Q, b, 0.0, x)
        gsl_blas_dtrsv(121, 111, 131, R, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_QRPT_Rsolve(QR, p, b, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif QR.size2 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    elif p.size != x.size:
        gsl_error('permutation size must match x size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_QRPT_Rsvx(QR, p, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size2 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    elif p.size != x.size:
        gsl_error('permutation size must match x size', 19)
        return 19
    else:
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_QRPT_update(Q, R, p, w, v):
    M = R.size1
    N = R.size2
    if Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be M x M if R is M x N', 20)
        return 20
    elif w.size != M:
        gsl_error('w must be length M if R is M x N', 19)
        return 19
    elif v.size != N:
        gsl_error('v must be length N if R is M x N', 19)
        return 19
    else:
        for k in range(M - 1 & 18446744073709551615, 0, -1):
            c = [0.0]
            s = [0.0]
            wk = w.data[0][w.data[1] + k * w.stride]
            wkm1 = w.data[0][w.data[1] + (k - 1 & 18446744073709551615) * w.stride]
            gsl_linalg_givens(wkm1, wk, (c, 0), (s, 0))
            gsl_linalg_givens_gv(w, k - 1 & 18446744073709551615, k, c[0], s[0])
            apply_givens_qr(M, N, Q, R, k - 1 & 18446744073709551615, k, c[0], s[0])
        w0 = w.data[0][w.data[1] + 0 * w.stride]
        for j in range(N):
            r0j = R.data[0][R.data[1] + 0 * R.tda + j]
            p_j = p.data[0][p.data[1] + j]
            vj = v.data[0][v.data[1] + p_j * v.stride]
            gsl_matrix_set(R, 0, j, r0j + w0 * vj)
        for k in range(1, M if M < N + 1 else N + 1):
            c = [0.0]
            s = [0.0]
            diag = R.data[0][R.data[1] + (k - 1 & 18446744073709551615) * R.tda + (k - 1 & 18446744073709551615)]
            offdiag = R.data[0][R.data[1] + k * R.tda + (k - 1 & 18446744073709551615)]
            gsl_linalg_givens(diag, offdiag, (c, 0), (s, 0))
            apply_givens_qr(M, N, Q, R, k - 1 & 18446744073709551615, k, c[0], s[0])
            gsl_matrix_set(R, k, k - 1 & 18446744073709551615, 0.0)
        return 0

def gsl_linalg_QRPT_rank(QR, tol):
    M = QR.size1
    N = QR.size2
    diag = gsl_matrix_const_diagonal(QR)
    r = 0
    if tol < 0.0:
        min_ = [0.0]
        max_ = [0.0]
        gsl_vector_minmax(diag.vector, (min_, 0), (max_, 0))
        absmax = abs(min_[0]) if abs(min_[0]) > abs(max_[0]) else abs(max_[0])
        ee = _int(_log(absmax) / 0.6931471805599453)
        eps = 20.0 * (M + N) * _pow(2.0, float(ee)) * 2.220446049250313e-16
    else:
        eps = tol
    for i in range(M if M < N else N):
        di = diag.vector.data[0][diag.vector.data[1] + i * diag.vector.stride]
        if abs(di) > eps:
            r += 1
    return r

def gsl_linalg_QRPT_rcond(QR, rcond, work):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
    elif work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        status = gsl_linalg_tri_rcond(121, R.matrix, rcond, work)
        return status
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.qr import gsl_linalg_QR_QTvec, gsl_linalg_QR_Qvec, gsl_linalg_QR_unpack
from ..linalg.inline import gsl_linalg_givens, gsl_linalg_givens_gv
from ..linalg.householder import gsl_linalg_householder_hm, gsl_linalg_householder_transform
from ..linalg.condest import gsl_linalg_tri_rcond
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_diagonal
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.swap import gsl_matrix_swap_columns
from ..permutation.inline import gsl_permutation_get
from ..permutation.init import gsl_permutation_init
from ..permutation.permutation import gsl_permutation_swap
from ..permutation.permute import gsl_permute_vector_inverse
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.minmax import gsl_vector_minmax
from ..vector.init import gsl_vector_set_zero
from ..vector.subvector import gsl_vector_subvector
from ..vector.swap import gsl_vector_swap_elements
