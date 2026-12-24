"""Translated from linalg/hermtd.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_linalg_hermtd_decomp(A, tau):
    if A.size1 != A.size2:
        gsl_error('hermitian tridiagonal decomposition requires square matrix', 20)
        return 20
    elif tau.size + 1 != A.size1:
        gsl_error('size of tau must be (matrix size - 1)', 19)
        return 19
    else:
        N = A.size1
        zero = gsl_complex_rect(0.0, 0.0)
        one = gsl_complex_rect(1.0, 0.0)
        neg_one = gsl_complex_rect(-1.0, 0.0)
        for i in range(N - 1 & 18446744073709551615):
            c = gsl_matrix_complex_column(A, i)
            v = gsl_vector_complex_subvector(c.vector, i + 1, N - (i + 1) & 18446744073709551615)
            tau_i = gsl_linalg_complex_householder_transform(v.vector)
            if i + 1 < N - 1 & 18446744073709551615 and (not (tau_i[0] == 0.0 and tau_i[1] == 0.0)):
                m = gsl_matrix_complex_submatrix(A, i + 1, i + 1, N - (i + 1) & 18446744073709551615, N - (i + 1) & 18446744073709551615)
                ei = gsl_vector_complex_get(v.vector, 0)
                x = gsl_vector_complex_subvector(tau, i, N - (i + 1) & 18446744073709551615)
                gsl_vector_complex_set(v.vector, 0, one)
                gsl_blas_zhemv(122, tau_i, m.matrix, v.vector, zero, x.vector)
                xv = [0.0, 0.0]
                txv = [0.0, 0.0]
                alpha = [0.0, 0.0]
                gsl_blas_zdotc(x.vector, v.vector, (xv, 0))
                txv = gsl_complex_mul(tau_i, xv)
                alpha = gsl_complex_mul_real(txv, -0.5)
                gsl_blas_zaxpy(alpha, v.vector, x.vector)
                gsl_blas_zher2(122, neg_one, v.vector, x.vector, m.matrix)
                gsl_vector_complex_set(v.vector, 0, ei)
            gsl_vector_complex_set(tau, i, tau_i)
        return 0

def gsl_linalg_hermtd_unpack(A, tau, U, diag, sdiag):
    if A.size1 != A.size2:
        gsl_error('matrix A must be sqaure', 20)
        return 20
    elif tau.size + 1 != A.size1:
        gsl_error('size of tau must be (matrix size - 1)', 19)
        return 19
    elif U.size1 != A.size1 or U.size2 != A.size1:
        gsl_error('size of U must match size of A', 19)
        return 19
    elif diag.size != A.size1:
        gsl_error('size of diagonal must match size of A', 19)
        return 19
    elif sdiag.size + 1 != A.size1:
        gsl_error('size of subdiagonal must be (matrix size - 1)', 19)
        return 19
    else:
        N = A.size1
        zd = gsl_matrix_complex_const_diagonal(A)
        zsd = gsl_matrix_complex_const_subdiagonal(A, 1)
        d = gsl_vector_complex_const_real(zd.vector)
        sd = gsl_vector_complex_const_real(zsd.vector)
        work = gsl_vector_complex_alloc(N)
        gsl_matrix_complex_set_identity(U)
        for i in range((N - 1 & 18446744073709551615) - 1, -1, -1):
            ti = gsl_vector_complex_get(tau, i)
            h = gsl_matrix_complex_const_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            m = gsl_matrix_complex_submatrix(U, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            w = gsl_vector_complex_subvector(work, 0, N - i - 1 & 18446744073709551615)
            gsl_linalg_complex_householder_left(ti, h.vector, m.matrix, w.vector)
        gsl_vector_memcpy(diag, d.vector)
        gsl_vector_memcpy(sdiag, sd.vector)
        gsl_vector_complex_free(work)
        return 0

def gsl_linalg_hermtd_unpack_T(A, diag, sdiag):
    if A.size1 != A.size2:
        gsl_error('matrix A must be sqaure', 20)
        return 20
    elif diag.size != A.size1:
        gsl_error('size of diagonal must match size of A', 19)
        return 19
    elif sdiag.size + 1 != A.size1:
        gsl_error('size of subdiagonal must be (matrix size - 1)', 19)
        return 19
    else:
        zd = gsl_matrix_complex_const_diagonal(A)
        zsd = gsl_matrix_complex_const_subdiagonal(A, 1)
        d = gsl_vector_complex_const_real(zd.vector)
        sd = gsl_vector_complex_const_real(zsd.vector)
        gsl_vector_memcpy(diag, d.vector)
        gsl_vector_memcpy(sdiag, sd.vector)
        return 0
from ..blas.blas import gsl_blas_zaxpy, gsl_blas_zdotc, gsl_blas_zhemv, gsl_blas_zher2
from ..complex.math import gsl_complex_mul, gsl_complex_mul_real
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..linalg.householdercomplex import gsl_linalg_complex_householder_left, gsl_linalg_complex_householder_transform
from ..matrix.rowcol import gsl_matrix_complex_column, gsl_matrix_complex_const_diagonal, gsl_matrix_complex_const_subcolumn, gsl_matrix_complex_const_subdiagonal
from ..matrix.init import gsl_matrix_complex_set_identity
from ..matrix.submatrix import gsl_matrix_complex_submatrix
from ..vector.init import gsl_vector_complex_alloc, gsl_vector_complex_free
from ..vector.reim import gsl_vector_complex_const_real
from ..vector.vector import gsl_vector_complex_get, gsl_vector_complex_set
from ..vector.subvector import gsl_vector_complex_subvector
from ..vector.copy import gsl_vector_memcpy
