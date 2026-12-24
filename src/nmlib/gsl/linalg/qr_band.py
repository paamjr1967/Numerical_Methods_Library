"""Translated from linalg/qr_band.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_linalg_QR_band_decomp_L2(M, p, q, AB, tau):
    N = AB.size1
    if tau.size != N:
        gsl_error('tau must have length N', 19)
        return 19
    elif AB.size2 != 2 * p + q + 1:
        gsl_error('dimensions of AB are inconsistent with (p,q)', 19)
        return 19
    else:
        minMN = M if M < N else N
        if p > 0:
            m = gsl_matrix_submatrix(AB, 0, 0, N, p)
            gsl_matrix_set_zero(m.matrix)
        for j in range(minMN):
            k1 = p + 1 if p + 1 < M - j & 18446744073709551615 else M - j & 18446744073709551615
            k2 = p + q if p + q < N - j - 1 & 18446744073709551615 else N - j - 1 & 18446744073709551615
            c = gsl_matrix_subrow(AB, j, p + q, k1)
            tau_j = gsl_linalg_householder_transform(c.vector)
            ptr = gsl_vector_ptr(c.vector, 0)
            gsl_vector_set(tau, j, tau_j)
            if k2 > 0:
                m = gsl_matrix_submatrix(AB, j + 1, p + q - 1 & 18446744073709551615, k2, k1)
                work = gsl_vector_subvector(tau, j + 1, k2)
                tmp = ptr[0][ptr[1]]
                m.matrix.tda = m.matrix.tda - 1 & 18446744073709551615
                ptr[0][ptr[1]] = 1.0
                gsl_linalg_householder_right(tau_j, c.vector, m.matrix, work.vector)
                ptr[0][ptr[1]] = tmp
        return 0

def gsl_linalg_QR_band_unpack_L2(p, q, QRB, tau, Q, R):
    M = Q.size1
    N = QRB.size1
    if Q.size2 != M:
        gsl_error('Q matrix must be square', 20)
        return 20
    elif R.size1 != M or R.size2 != N:
        gsl_error('R matrix must be M x N', 20)
        return 20
    elif tau.size < (M if M < N else N):
        gsl_error('size of tau must be at least MIN(M,N)', 19)
        return 19
    elif QRB.size2 != 2 * p + q + 1:
        gsl_error('dimensions of QRB are inconsistent with (p,q)', 19)
        return 19
    else:
        gsl_matrix_set_identity(Q)
        for i in range((M if M < N else N) - 1, -1, -1):
            k1 = p + 1 if p + 1 < M - i & 18446744073709551615 else M - i & 18446744073709551615
            h = gsl_matrix_const_subrow(QRB, i, p + q, k1)
            m = gsl_matrix_submatrix(Q, i, i, k1, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            work = gsl_matrix_subcolumn(R, 0, 0, M - i & 18446744073709551615)
            ptr = gsl_vector_ptr(h.vector, 0)
            tmp = ptr[0][ptr[1]]
            ptr[0][ptr[1]] = 1.0
            gsl_linalg_householder_left(ti, h.vector, m.matrix, work.vector)
            ptr[0][ptr[1]] = tmp
        gsl_matrix_set_zero(R)
        for i in range((p + q if p + q < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615) + 1):
            src = gsl_matrix_const_subcolumn(QRB, p + q - i & 18446744073709551615, i, M if M < N - i & 18446744073709551615 else N - i & 18446744073709551615)
            dest = gsl_matrix_superdiagonal(R, i)
            gsl_vector_memcpy(dest.vector, src.vector)
        return 0
from .._err import gsl_error
from ..linalg.householder import gsl_linalg_householder_left, gsl_linalg_householder_right, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_const_subcolumn, gsl_matrix_const_subrow, gsl_matrix_subcolumn, gsl_matrix_subrow, gsl_matrix_superdiagonal
from ..matrix.init import gsl_matrix_set_identity, gsl_matrix_set_zero
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
