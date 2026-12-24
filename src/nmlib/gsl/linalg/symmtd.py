"""Translated from linalg/symmtd.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_linalg_symmtd_decomp(A, tau):
    if A.size1 != A.size2:
        gsl_error('symmetric tridiagonal decomposition requires square matrix', 20)
        return 20
    elif tau.size + 1 != A.size1:
        gsl_error('size of tau must be N-1', 19)
        return 19
    else:
        N = A.size1
        for i in range(N - 2 & 18446744073709551615):
            v = gsl_matrix_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(v.vector)
            if tau_i != 0.0:
                m = gsl_matrix_submatrix(A, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
                ei = v.vector.data[0][v.vector.data[1] + 0 * v.vector.stride]
                x = gsl_vector_subvector(tau, i, N - i - 1 & 18446744073709551615)
                gsl_vector_set(v.vector, 0, 1.0)
                gsl_blas_dsymv(122, tau_i, m.matrix, v.vector, 0.0, x.vector)
                xv = [0.0]
                gsl_blas_ddot(x.vector, v.vector, (xv, 0))
                alpha = -0.5 * tau_i * xv[0]
                gsl_blas_daxpy(alpha, v.vector, x.vector)
                gsl_blas_dsyr2(122, -1.0, v.vector, x.vector, m.matrix)
                gsl_vector_set(v.vector, 0, ei)
            gsl_vector_set(tau, i, tau_i)
        return 0

def gsl_linalg_symmtd_unpack(A, tau, Q, diag, sdiag):
    if A.size1 != A.size2:
        gsl_error('matrix A must be square', 20)
        return 20
    elif tau.size + 1 != A.size1:
        gsl_error('size of tau must be (matrix size - 1)', 19)
        return 19
    elif Q.size1 != A.size1 or Q.size2 != A.size1:
        gsl_error('size of Q must match size of A', 19)
        return 19
    elif diag.size != A.size1:
        gsl_error('size of diagonal must match size of A', 19)
        return 19
    elif sdiag.size + 1 != A.size1:
        gsl_error('size of subdiagonal must be (matrix size - 1)', 19)
        return 19
    else:
        N = A.size1
        d = gsl_matrix_const_diagonal(A)
        sd = gsl_matrix_const_subdiagonal(A, 1)
        gsl_matrix_set_identity(Q)
        for i in range((N - 2 & 18446744073709551615) - 1, -1, -1):
            h = gsl_matrix_const_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            m = gsl_matrix_submatrix(Q, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            work = gsl_vector_subvector(diag, 0, N - i - 1 & 18446744073709551615)
            ptr = gsl_vector_ptr(h.vector, 0)
            tmp = ptr[0][ptr[1]]
            ptr[0][ptr[1]] = 1.0
            gsl_linalg_householder_left(ti, h.vector, m.matrix, work.vector)
            ptr[0][ptr[1]] = tmp
        gsl_vector_memcpy(diag, d.vector)
        gsl_vector_memcpy(sdiag, sd.vector)
        return 0

def gsl_linalg_symmtd_unpack_T(A, diag, sdiag):
    if A.size1 != A.size2:
        gsl_error('matrix A must be square', 20)
        return 20
    elif diag.size != A.size1:
        gsl_error('size of diagonal must match size of A', 19)
        return 19
    elif sdiag.size + 1 != A.size1:
        gsl_error('size of subdiagonal must be (matrix size - 1)', 19)
        return 19
    else:
        d = gsl_matrix_const_diagonal(A)
        sd = gsl_matrix_const_subdiagonal(A, 1)
        gsl_vector_memcpy(diag, d.vector)
        gsl_vector_memcpy(sdiag, sd.vector)
        return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dsymv, gsl_blas_dsyr2
from .._err import gsl_error
from ..linalg.householder import gsl_linalg_householder_left, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_const_diagonal, gsl_matrix_const_subcolumn, gsl_matrix_const_subdiagonal, gsl_matrix_subcolumn
from ..matrix.init import gsl_matrix_set_identity
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
