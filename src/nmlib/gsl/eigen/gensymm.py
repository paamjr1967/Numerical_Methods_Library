"""Translated from eigen/gensymm.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_eigen_gensymm_workspace

def gsl_eigen_gensymm_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_gensymm_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.symm_workspace_p = gsl_eigen_symm_alloc(n)
    if not w.symm_workspace_p is not None:
        gsl_eigen_gensymm_free(w)
        gsl_error('failed to allocate space for symm workspace', 8)
        return None
    return w

def gsl_eigen_gensymm_free(w):
    if not w is not None:
        return
    if w.symm_workspace_p is not None:
        gsl_eigen_symm_free(w.symm_workspace_p)

def gsl_eigen_gensymm(A, B, eval, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif N != B.size1 or N != B.size2:
        gsl_error('B matrix dimensions must match A', 19)
        return 19
    elif eval.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif w.size != N:
        gsl_error('matrix size does not match workspace', 19)
        return 19
    else:
        s = gsl_linalg_cholesky_decomp1(B)
        if s != 0:
            return s
        gsl_eigen_gensymm_standardize(A, B)
        s = gsl_eigen_symm(A, eval, w.symm_workspace_p)
        return s

def gsl_eigen_gensymm_standardize(A, B):
    return gensymm_standardize_L3(A, B)

def gensymm_standardize_L2(A, B):
    N = A.size1
    for i in range(N):
        a = A.data[0][A.data[1] + i * A.tda + i]
        b = B.data[0][B.data[1] + i * B.tda + i]
        a = _fdiv(a, b * b)
        gsl_matrix_set(A, i, i, a)
        if i < N - 1 & 18446744073709551615:
            ai = gsl_matrix_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            ma = gsl_matrix_submatrix(A, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            bi = gsl_matrix_const_subcolumn(B, i, i + 1, N - i - 1 & 18446744073709551615)
            mb = gsl_matrix_const_submatrix(B, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            gsl_blas_dscal(1.0 / b if b else _fdiv(1.0, b), ai.vector)
            c = -0.5 * a
            gsl_blas_daxpy(c, bi.vector, ai.vector)
            gsl_blas_dsyr2(122, -1.0, ai.vector, bi.vector, ma.matrix)
            gsl_blas_daxpy(c, bi.vector, ai.vector)
            gsl_blas_dtrsv(122, 111, 131, mb.matrix, ai.vector)
    return 0

def gensymm_standardize_L3(A, B):
    N = A.size1
    if N <= 24:
        return gensymm_standardize_L2(A, B)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A21 = gsl_matrix_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, N2, N2)
        B11 = gsl_matrix_const_submatrix(B, 0, 0, N1, N1)
        B21 = gsl_matrix_const_submatrix(B, N1, 0, N2, N1)
        B22 = gsl_matrix_const_submatrix(B, N1, N1, N2, N2)
        status = gensymm_standardize_L3(A11.matrix, B11.matrix)
        if status:
            return status
        gsl_blas_dtrsm(142, 122, 112, 131, 1.0, B11.matrix, A21.matrix)
        gsl_blas_dsymm(142, 122, -0.5, A11.matrix, B21.matrix, 1.0, A21.matrix)
        gsl_blas_dsyr2k(122, 111, -1.0, A21.matrix, B21.matrix, 1.0, A22.matrix)
        gsl_blas_dsymm(142, 122, -0.5, A11.matrix, B21.matrix, 1.0, A21.matrix)
        gsl_blas_dtrsm(141, 122, 111, 131, 1.0, B22.matrix, A21.matrix)
        status = gensymm_standardize_L3(A22.matrix, B22.matrix)
        if status:
            return status
        return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dscal, gsl_blas_dsymm, gsl_blas_dsyr2, gsl_blas_dsyr2k, gsl_blas_dtrsm, gsl_blas_dtrsv
from ..eigen.symm import gsl_eigen_symm, gsl_eigen_symm_alloc, gsl_eigen_symm_free
from .._err import gsl_error
from ..linalg.cholesky import gsl_linalg_cholesky_decomp1
from ..matrix.rowcol import gsl_matrix_const_subcolumn, gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
