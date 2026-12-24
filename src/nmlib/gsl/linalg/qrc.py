"""Translated from linalg/qrc.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Copyright (C) 2017 Christian Krueger
Copyright (C) 2020 Patrick Alken
Author:  G. Jungman, modified by C. Krueger
GNU General Public License, version 3 or later.
"""

def gsl_linalg_complex_QR_decomp(A, tau):
    M = A.size1
    N = A.size2
    if tau.size != N:
        gsl_error('size of tau must be N', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_complex_subcolumn(A, i, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_complex_householder_transform(c.vector)
            gsl_vector_complex_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_complex_submatrix(A, i, i + 1, M - i & 18446744073709551615, N - i - 1 & 18446744073709551615)
                tau_i_conj = gsl_complex_conjugate(tau_i)
                work = gsl_vector_complex_subvector(tau, i + 1, N - i - 1 & 18446744073709551615)
                gsl_linalg_complex_householder_left(tau_i_conj, c.vector, m.matrix, work.vector)
        return 0

def gsl_linalg_complex_QR_solve(QR, tau, b, x):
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
        gsl_vector_complex_memcpy(x, b)
        gsl_linalg_complex_QR_svx(QR, tau, x)
        return 0

def gsl_linalg_complex_QR_svx(QR, tau, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size1 != x.size:
        gsl_error('matrix size must match x/rhs size', 19)
        return 19
    else:
        gsl_linalg_complex_QR_QHvec(QR, tau, x)
        gsl_blas_ztrsv(121, 111, 131, QR, x)
        return 0

def gsl_linalg_complex_QR_lssolve(QR, tau, b, x, residual):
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
        R = gsl_matrix_complex_const_submatrix(QR, 0, 0, N, N)
        c = gsl_vector_complex_subvector(residual, 0, N)
        gsl_vector_complex_memcpy(residual, b)
        gsl_linalg_complex_QR_QHvec(QR, tau, residual)
        gsl_vector_complex_memcpy(x, c.vector)
        gsl_blas_ztrsv(121, 111, 131, R.matrix, x)
        gsl_vector_complex_set_zero(c.vector)
        gsl_linalg_complex_QR_Qvec(QR, tau, residual)
        return 0

def gsl_linalg_complex_QR_QHvec(QR, tau, v):
    M = QR.size1
    N = QR.size2
    if tau.size != N:
        gsl_error('size of tau must be N', 19)
        return 19
    elif v.size != M:
        gsl_error('vector size must be M', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            h = gsl_matrix_complex_const_subcolumn(QR, i, i, M - i & 18446744073709551615)
            w = gsl_vector_complex_subvector(v, i, M - i & 18446744073709551615)
            ti = gsl_vector_complex_get(tau, i)
            ti_conj = gsl_complex_conjugate(ti)
            gsl_linalg_complex_householder_hv(ti_conj, h.vector, w.vector)
        return 0

def gsl_linalg_complex_QR_Qvec(QR, tau, v):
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
            c = gsl_matrix_complex_const_column(QR, i)
            h = gsl_vector_complex_const_subvector(c.vector, i, M - i & 18446744073709551615)
            w = gsl_vector_complex_subvector(v, i, M - i & 18446744073709551615)
            ti = gsl_vector_complex_get(tau, i)
            gsl_linalg_complex_householder_hv(ti, h.vector, w.vector)
        return 0

def gsl_linalg_complex_QR_unpack(QR, tau, Q, R):
    M = QR.size1
    N = QR.size2
    if Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be M x M', 20)
        return 20
    elif R.size1 != M or R.size2 != N:
        gsl_error('R matrix must be M x N', 20)
        return 20
    elif tau.size != N:
        gsl_error('size of tau must be N', 19)
        return 19
    else:
        gsl_matrix_complex_set_identity(Q)
        for i in range((M if M < N else N) - 1, -1, -1):
            c = gsl_matrix_complex_const_column(QR, i)
            h = gsl_vector_complex_const_subvector(c.vector, i, M - i & 18446744073709551615)
            m = gsl_matrix_complex_submatrix(Q, i, i, M - i & 18446744073709551615, M - i & 18446744073709551615)
            ti = gsl_vector_complex_get(tau, i)
            work = gsl_matrix_complex_subcolumn(R, 0, 0, M - i & 18446744073709551615)
            gsl_linalg_complex_householder_left(ti, h.vector, m.matrix, work.vector)
        for i in range(M):
            j = 0
            while j < i and j < N:
                gsl_matrix_complex_set(R, i, j, gsl_complex_rect(0.0, 0.0))
                j += 1
            for j in range(i, N):
                gsl_matrix_complex_set(R, i, j, gsl_matrix_complex_get(QR, i, j))
        return 0
from ..blas.blas import gsl_blas_ztrsv
from ..complex.math import gsl_complex_conjugate
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..linalg.householdercomplex import gsl_linalg_complex_householder_hv, gsl_linalg_complex_householder_left, gsl_linalg_complex_householder_transform
from ..matrix.rowcol import gsl_matrix_complex_const_column, gsl_matrix_complex_const_subcolumn, gsl_matrix_complex_subcolumn
from ..matrix.submatrix import gsl_matrix_complex_const_submatrix, gsl_matrix_complex_submatrix
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_set
from ..matrix.init import gsl_matrix_complex_set_identity
from ..vector.subvector import gsl_vector_complex_const_subvector, gsl_vector_complex_subvector
from ..vector.vector import gsl_vector_complex_get, gsl_vector_complex_set
from ..vector.copy import gsl_vector_complex_memcpy
from ..vector.init import gsl_vector_complex_set_zero
