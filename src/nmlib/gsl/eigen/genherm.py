"""Translated from eigen/genherm.c of the GNU Scientific Library 2.9.
Copyright (C) 2007, 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_eigen_genherm_workspace

def gsl_eigen_genherm_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_genherm_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.herm_workspace_p = gsl_eigen_herm_alloc(n)
    if not w.herm_workspace_p is not None:
        gsl_eigen_genherm_free(w)
        gsl_error('failed to allocate space for herm workspace', 8)
        return None
    return w

def gsl_eigen_genherm_free(w):
    if not w is not None:
        return
    if w.herm_workspace_p is not None:
        gsl_eigen_herm_free(w.herm_workspace_p)

def gsl_eigen_genherm(A, B, eval, w):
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
        s = gsl_linalg_complex_cholesky_decomp(B)
        if s != 0:
            return s
        gsl_eigen_genherm_standardize(A, B)
        s = gsl_eigen_herm(A, eval, w.herm_workspace_p)
        return s

def gsl_eigen_genherm_standardize(A, B):
    return genherm_standardize_L3(A, B)

def genherm_standardize_L2(A, B):
    N = A.size1
    y = [0.0, 0.0]
    z = [0.0, 0.0]
    z[1] = 0.0
    for i in range(N):
        y = gsl_matrix_complex_get(A, i, i)
        a = y[0]
        y = gsl_matrix_complex_get(B, i, i)
        b = y[0]
        a = _fdiv(a, b * b)
        z[0] = a
        gsl_matrix_complex_set(A, i, i, z)
        if i < N - 1 & 18446744073709551615:
            ai = gsl_matrix_complex_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            ma = gsl_matrix_complex_submatrix(A, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            bi = gsl_matrix_complex_const_subcolumn(B, i, i + 1, N - i - 1 & 18446744073709551615)
            mb = gsl_matrix_complex_const_submatrix(B, i + 1, i + 1, N - i - 1 & 18446744073709551615, N - i - 1 & 18446744073709551615)
            gsl_blas_zdscal(1.0 / b if b else _fdiv(1.0, b), ai.vector)
            z[0] = -0.5 * a
            gsl_blas_zaxpy(z, bi.vector, ai.vector)
            gsl_blas_zher2(122, gsl_complex_rect(-1.0, 0.0), ai.vector, bi.vector, ma.matrix)
            gsl_blas_zaxpy(z, bi.vector, ai.vector)
            gsl_blas_ztrsv(122, 111, 131, mb.matrix, ai.vector)
    return 0

def genherm_standardize_L3(A, B):
    N = A.size1
    if N <= 24:
        return genherm_standardize_L2(A, B)
    else:
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_complex_submatrix(A, 0, 0, N1, N1)
        A21 = gsl_matrix_complex_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_complex_submatrix(A, N1, N1, N2, N2)
        B11 = gsl_matrix_complex_const_submatrix(B, 0, 0, N1, N1)
        B21 = gsl_matrix_complex_const_submatrix(B, N1, 0, N2, N1)
        B22 = gsl_matrix_complex_const_submatrix(B, N1, N1, N2, N2)
        MHALF = gsl_complex_rect(-0.5, 0.0)
        status = genherm_standardize_L3(A11.matrix, B11.matrix)
        if status:
            return status
        gsl_blas_ztrsm(142, 122, 113, 131, gsl_complex_rect(1.0, 0.0), B11.matrix, A21.matrix)
        gsl_blas_zhemm(142, 122, MHALF, A11.matrix, B21.matrix, gsl_complex_rect(1.0, 0.0), A21.matrix)
        gsl_blas_zher2k(122, 111, gsl_complex_rect(-1.0, 0.0), A21.matrix, B21.matrix, 1.0, A22.matrix)
        gsl_blas_zhemm(142, 122, MHALF, A11.matrix, B21.matrix, gsl_complex_rect(1.0, 0.0), A21.matrix)
        gsl_blas_ztrsm(141, 122, 111, 131, gsl_complex_rect(1.0, 0.0), B22.matrix, A21.matrix)
        status = genherm_standardize_L3(A22.matrix, B22.matrix)
        if status:
            return status
        return 0
from ..blas.blas import gsl_blas_zaxpy, gsl_blas_zdscal, gsl_blas_zhemm, gsl_blas_zher2, gsl_blas_zher2k, gsl_blas_ztrsm, gsl_blas_ztrsv
from ..complex.inline import gsl_complex_rect
from ..eigen.herm import gsl_eigen_herm, gsl_eigen_herm_alloc, gsl_eigen_herm_free
from .._err import gsl_error
from ..linalg.choleskyc import gsl_linalg_complex_cholesky_decomp
from ..matrix.rowcol import gsl_matrix_complex_const_subcolumn, gsl_matrix_complex_subcolumn
from ..matrix.submatrix import gsl_matrix_complex_const_submatrix, gsl_matrix_complex_submatrix
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_set
