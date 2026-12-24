"""Translated from linalg/qr.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Copyright (C) 2019 Patrick Alken
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""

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

def gsl_linalg_QR_decomp(A, tau):
    N = A.size2
    if tau.size != N:
        return gsl_linalg_QR_decomp_old(A, tau)
    else:
        M = A.size1
        for i in range(M if M < N else N):
            c = gsl_matrix_subcolumn(A, i, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(c.vector)
            ptr = gsl_vector_ptr(c.vector, 0)
            gsl_vector_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_submatrix(A, i, i + 1, M - i & 18446744073709551615, N - i - 1 & 18446744073709551615)
                work = gsl_vector_subvector(tau, i + 1, N - i - 1 & 18446744073709551615)
                tmp = ptr[0][ptr[1]]
                ptr[0][ptr[1]] = 1.0
                gsl_linalg_householder_left(tau_i, c.vector, m.matrix, work.vector)
                ptr[0][ptr[1]] = tmp
        return 0

def gsl_linalg_QR_decomp_old(A, tau):
    M = A.size1
    N = A.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_subcolumn(A, i, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(c.vector)
            gsl_vector_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_submatrix(A, i, i + 1, M - i & 18446744073709551615, N - (i + 1) & 18446744073709551615)
                gsl_linalg_householder_hm(tau_i, c.vector, m.matrix)
        return 0

def gsl_linalg_QR_solve(QR, tau, b, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif QR.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_linalg_QR_svx(QR, tau, x)
        return 0

def gsl_linalg_QR_svx(QR, tau, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != x.size:
        gsl_error('matrix size must match x/rhs size', 19)
        return 19
    else:
        gsl_linalg_QR_QTvec(QR, tau, x)
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        return 0

def gsl_linalg_QR_lssolve(QR, tau, b, x, residual):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('QR matrix must have M>=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        c = gsl_vector_subvector(residual, 0, N)
        gsl_vector_memcpy(residual, b)
        gsl_linalg_QR_QTvec(QR, tau, residual)
        gsl_vector_memcpy(x, c.vector)
        gsl_blas_dtrsv(121, 111, 131, R.matrix, x)
        gsl_vector_set_zero(c.vector)
        gsl_linalg_QR_Qvec(QR, tau, residual)
        return 0

def gsl_linalg_QR_Rsolve(QR, b, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif QR.size2 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        return 0

def gsl_linalg_QR_Rsvx(QR, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != x.size:
        gsl_error('matrix size must match rhs size', 19)
        return 19
    else:
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        return 0

def gsl_linalg_R_solve(R, b, x):
    if R.size1 != R.size2:
        gsl_error('R matrix must be square', 20)
        return 20
    elif R.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif R.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(121, 111, 131, R, x)
        return 0

def gsl_linalg_R_svx(R, x):
    if R.size1 != R.size2:
        gsl_error('R matrix must be square', 20)
        return 20
    elif R.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_blas_dtrsv(121, 111, 131, R, x)
        return 0

def gsl_linalg_QR_QTvec(QR, tau, v):
    M = QR.size1
    N = QR.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif v.size != M:
        gsl_error('vector size must be M', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            h = gsl_matrix_const_subcolumn(QR, i, i, M - i & 18446744073709551615)
            w = gsl_vector_subvector(v, i, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hv(ti, h.vector, w.vector)
        return 0

def gsl_linalg_QR_Qvec(QR, tau, v):
    M = QR.size1
    N = QR.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif v.size != M:
        gsl_error('vector size must be M', 19)
        return 19
    else:
        for i in range((M if M < N else N) - 1, -1, -1):
            c = gsl_matrix_const_column(QR, i)
            h = gsl_vector_const_subvector(c.vector, i, M - i & 18446744073709551615)
            w = gsl_vector_subvector(v, i, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hv(ti, h.vector, w.vector)
        return 0

def gsl_linalg_QR_QTmat(QR, tau, A):
    M = QR.size1
    N = QR.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif A.size1 != M:
        gsl_error('matrix must have M rows', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_const_column(QR, i)
            h = gsl_vector_const_subvector(c.vector, i, M - i & 18446744073709551615)
            m = gsl_matrix_submatrix(A, i, 0, M - i & 18446744073709551615, A.size2)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hm(ti, h.vector, m.matrix)
        return 0

def gsl_linalg_QR_matQ(QR, tau, A):
    M = QR.size1
    N = QR.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif A.size2 != M:
        gsl_error('matrix must have M columns', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_const_column(QR, i)
            h = gsl_vector_const_subvector(c.vector, i, M - i & 18446744073709551615)
            m = gsl_matrix_submatrix(A, 0, i, A.size1, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_mh(ti, h.vector, m.matrix)
        return 0

def gsl_linalg_QR_unpack(QR, tau, Q, R):
    M = QR.size1
    N = QR.size2
    if Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be M x M', 20)
        return 20
    elif R.size1 != M or R.size2 != N:
        gsl_error('R matrix must be M x N', 20)
        return 20
    elif tau.size < (M if M < N else N):
        gsl_error('size of tau must be at least MIN(M,N)', 19)
        return 19
    else:
        gsl_matrix_set_identity(Q)
        for i in range((M if M < N else N) - 1, -1, -1):
            h = gsl_matrix_const_subcolumn(QR, i, i, M - i & 18446744073709551615)
            m = gsl_matrix_submatrix(Q, i, i, M - i & 18446744073709551615, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hm(ti, h.vector, m.matrix)
        for i in range(M):
            j = 0
            while j < i and j < N:
                gsl_matrix_set(R, i, j, 0.0)
                j += 1
            for j in range(i, N):
                gsl_matrix_set(R, i, j, QR.data[0][QR.data[1] + i * QR.tda + j])
        return 0

def gsl_linalg_QR_update(Q, R, w, v):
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
            vj = v.data[0][v.data[1] + j * v.stride]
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

def gsl_linalg_QR_QRsolve(Q, R, b, x):
    M = R.size1
    N = R.size2
    if M != N:
        return 20
    elif (Q.size1 != M or b.size != M) or x.size != M:
        return 19
    else:
        gsl_blas_dgemv(112, 1.0, Q, b, 0.0, x)
        gsl_blas_dtrsv(121, 111, 131, R, x)
        return 0

def gsl_linalg_QR_rcond(QR, rcond, work):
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
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.inline import gsl_linalg_givens, gsl_linalg_givens_gv
from ..linalg.householder import gsl_linalg_householder_hm, gsl_linalg_householder_hv, gsl_linalg_householder_left, gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..linalg.condest import gsl_linalg_tri_rcond
from ..matrix.rowcol import gsl_matrix_const_column, gsl_matrix_const_subcolumn, gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_identity
from ..vector.subvector import gsl_vector_const_subvector, gsl_vector_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_zero
