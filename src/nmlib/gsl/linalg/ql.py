"""Translated from linalg/ql.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_linalg_QL_decomp(A, tau):
    M = A.size1
    N = A.size2
    if tau.size != N:
        gsl_error('size of tau must be N', 19)
        return 19
    else:
        K = M if M < N else N
        for i in range(K):
            c = gsl_matrix_subcolumn(A, N - i - 1 & 18446744073709551615, 0, M - i & 18446744073709551615)
            alpha = gsl_matrix_ptr(A, M - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            tau_j = gsl_linalg_householder_transform2(alpha, c.vector)
            if i + 1 < N:
                work = gsl_vector_subvector(tau, 0, N - i - 1 & 18446744073709551615)
                m = gsl_matrix_submatrix(A, 0, 0, M - i & 18446744073709551615, N - i - 1 & 18446744073709551615)
                tmp = alpha[0][alpha[1]]
                alpha[0][alpha[1]] = 1.0
                gsl_linalg_householder_left(tau_j, c.vector, m.matrix, work.vector)
                alpha[0][alpha[1]] = tmp
            gsl_vector_set(tau, N - i - 1 & 18446744073709551615, tau_j)
        return 0

def gsl_linalg_QL_unpack(QL, tau, Q, L):
    M = QL.size1
    N = QL.size2
    if Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be M x M', 20)
        return 20
    elif L.size1 != M or L.size2 != N:
        gsl_error('L matrix must be M x N', 20)
        return 20
    elif tau.size != N:
        gsl_error('size of tau must be N', 19)
        return 19
    else:
        K = M if M < N else N
        gsl_matrix_set_identity(Q)
        for i in range(K):
            h = gsl_matrix_const_subcolumn(QL, N - K + i & 18446744073709551615, 0, M - K + i + 1 & 18446744073709551615)
            m = gsl_matrix_submatrix(Q, 0, 0, M - K + i + 1 & 18446744073709551615, M - K + i + 1 & 18446744073709551615)
            work = gsl_matrix_subcolumn(L, 0, 0, M - K + i + 1 & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + (N - K + i & 18446744073709551615) * tau.stride]
            ptr = gsl_matrix_ptr(QL, M - K + i & 18446744073709551615, N - K + i & 18446744073709551615)
            tmp = ptr[0][ptr[1]]
            ptr[0][ptr[1]] = 1.0
            gsl_linalg_householder_left(ti, h.vector, m.matrix, work.vector)
            ptr[0][ptr[1]] = tmp
        gsl_matrix_set_zero(L)
        if M >= N:
            src = gsl_matrix_const_submatrix(QL, M - N & 18446744073709551615, 0, N, N)
            dest = gsl_matrix_submatrix(L, M - N & 18446744073709551615, 0, N, N)
            gsl_matrix_tricpy(122, 131, dest.matrix, src.matrix)
        else:
            src1 = gsl_matrix_const_submatrix(QL, 0, 0, M, N - M & 18446744073709551615)
            dest1 = gsl_matrix_submatrix(L, 0, 0, M, N - M & 18446744073709551615)
            src2 = gsl_matrix_const_submatrix(QL, 0, N - M & 18446744073709551615, M, M)
            dest2 = gsl_matrix_submatrix(L, 0, N - M & 18446744073709551615, M, M)
            gsl_matrix_memcpy(dest1.matrix, src1.matrix)
            gsl_matrix_tricpy(122, 131, dest2.matrix, src2.matrix)
        return 0
from .._err import gsl_error
from ..linalg.householder import gsl_linalg_householder_left, gsl_linalg_householder_transform2
from ..matrix.rowcol import gsl_matrix_const_subcolumn, gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.copy import gsl_matrix_memcpy, gsl_matrix_tricpy
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.init import gsl_matrix_set_identity, gsl_matrix_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.subvector import gsl_vector_subvector
