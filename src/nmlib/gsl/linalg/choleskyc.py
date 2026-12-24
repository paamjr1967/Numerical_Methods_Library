"""Translated from linalg/choleskyc.c of the GNU Scientific Library 2.9.
Copyright (C) 2007, 2019, 2022 Patrick Alken
Copyright (C) 2010 Huan Wu
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_linalg_complex_cholesky_decomp(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    else:
        return complex_cholesky_decomp_L3(A)

def gsl_linalg_complex_cholesky_solve(cholesky, b, x):
    if cholesky.size1 != cholesky.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif cholesky.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif cholesky.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_complex_memcpy(x, b)
        return gsl_linalg_complex_cholesky_svx(cholesky, x)

def gsl_linalg_complex_cholesky_svx(cholesky, x):
    if cholesky.size1 != cholesky.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif cholesky.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_blas_ztrsv(122, 111, 131, cholesky, x)
        gsl_blas_ztrsv(122, 113, 131, cholesky, x)
        return 0

def gsl_linalg_complex_cholesky_invert(LLT):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    else:
        N = LLT.size1
        status = gsl_linalg_complex_tri_invert(122, 131, LLT)
        if status:
            return status
        status = gsl_linalg_complex_tri_LHL(LLT)
        if status:
            return status
        for i in range(1, N):
            for j in range(i):
                z = gsl_matrix_complex_get(LLT, i, j)
                gsl_matrix_complex_set(LLT, j, i, gsl_complex_conjugate(z))
        return 0

def gsl_linalg_complex_cholesky_scale(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('A is not a square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for i in range(N):
            Aii = gsl_matrix_complex_get(A, i, i)
            Aii_re = Aii[0]
            if Aii_re <= 0.0:
                gsl_vector_set(S, i, 1.0)
            else:
                gsl_vector_set(S, i, _fdiv(1.0, _sqrt(Aii_re)))
        return 0

def gsl_linalg_complex_cholesky_scale_apply(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('A is not a square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for j in range(N):
            sj = S.data[0][S.data[1] + j * S.stride]
            for i in range(j, N):
                si = S.data[0][S.data[1] + i * S.stride]
                Aij = gsl_matrix_complex_ptr(A, i, j)
                Aij[0][Aij[1]:Aij[1] + 2] = gsl_complex_mul_real(Aij[0][Aij[1]:Aij[1] + 2], si * sj)
        return 0

def gsl_linalg_complex_cholesky_decomp2(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('cholesky decomposition requires square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        status = gsl_linalg_complex_cholesky_scale(A, S)
        if status:
            return status
        status = gsl_linalg_complex_cholesky_scale_apply(A, S)
        if status:
            return status
        status = gsl_linalg_complex_cholesky_decomp(A)
        if status:
            return status
        return 0

def gsl_linalg_complex_cholesky_svx2(LLT, S, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size2 != S.size:
        gsl_error('matrix size must match S', 19)
        return 19
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        vector_complex_mul_real(x, S)
        gsl_blas_ztrsv(122, 111, 131, LLT, x)
        gsl_blas_ztrsv(122, 113, 131, LLT, x)
        vector_complex_mul_real(x, S)
        return 0

def gsl_linalg_complex_cholesky_solve2(LLT, S, b, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size1 != S.size:
        gsl_error('matrix size must match S size', 19)
        return 19
    elif LLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_complex_memcpy(x, b)
        status = gsl_linalg_complex_cholesky_svx2(LLT, S, x)
        return status

def cholesky_complex_conj_vector(v):
    for i in range(v.size):
        vi = gsl_vector_complex_ptr(v, i)
        vi[0][vi[1] + 1] = -vi[0][vi[1] + 1]

def complex_cholesky_decomp_L2(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    else:
        z = [0.0, 0.0]
        for j in range(N):
            z[:] = gsl_matrix_complex_get(A, j, j)
            ajj = z[0]
            if j > 0:
                aj = gsl_matrix_complex_const_subrow(A, j, 0, j)
                gsl_blas_zdotc(aj.vector, aj.vector, (z, 0))
                ajj -= z[0]
            if ajj <= 0.0:
                gsl_error('matrix is not positive definite', 1)
                return 1
            ajj = _sqrt(ajj)
            z[0] = ajj
            z[1] = 0.0
            gsl_matrix_complex_set(A, j, j, z)
            if j < N - 1 & 18446744073709551615:
                av = gsl_matrix_complex_subcolumn(A, j, j + 1, N - j - 1 & 18446744073709551615)
                if j > 0:
                    aj_1 = gsl_matrix_complex_subrow(A, j, 0, j)
                    am = gsl_matrix_complex_submatrix(A, j + 1, 0, N - j - 1 & 18446744073709551615, j)
                    cholesky_complex_conj_vector(aj_1.vector)
                    gsl_blas_zgemv(111, gsl_complex_rect(-1.0, 0.0), am.matrix, aj_1.vector, gsl_complex_rect(1.0, 0.0), av.vector)
                    cholesky_complex_conj_vector(aj_1.vector)
                gsl_blas_zdscal(1.0 / ajj if ajj else _fdiv(1.0, ajj), av.vector)
        return 0

def complex_cholesky_decomp_L3(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    elif N <= 24:
        return complex_cholesky_decomp_L2(A)
    else:
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_complex_submatrix(A, 0, 0, N1, N1)
        A21 = gsl_matrix_complex_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_complex_submatrix(A, N1, N1, N2, N2)
        status = complex_cholesky_decomp_L3(A11.matrix)
        if status:
            return status
        gsl_blas_ztrsm(142, 122, 113, 131, gsl_complex_rect(1.0, 0.0), A11.matrix, A21.matrix)
        gsl_blas_zherk(122, 111, -1.0, A21.matrix, 1.0, A22.matrix)
        status = complex_cholesky_decomp_L3(A22.matrix)
        if status:
            return status
        return 0

def vector_complex_mul_real(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            br = b.data[0][b.data[1] + i * stride_b]
            a.data[0][a.data[1] + 2 * i * stride_a] *= br
            a.data[0][a.data[1] + (2 * i * stride_a + 1)] *= br
        return 0
from ..blas.blas import gsl_blas_zdotc, gsl_blas_zdscal, gsl_blas_zgemv, gsl_blas_zherk, gsl_blas_ztrsm, gsl_blas_ztrsv
from ..complex.math import gsl_complex_conjugate, gsl_complex_mul_real
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..linalg.trimult_complex import gsl_linalg_complex_tri_LHL
from ..linalg.invtri_complex import gsl_linalg_complex_tri_invert
from ..matrix.rowcol import gsl_matrix_complex_const_subrow, gsl_matrix_complex_subcolumn, gsl_matrix_complex_subrow
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_ptr, gsl_matrix_complex_set
from ..matrix.submatrix import gsl_matrix_complex_submatrix
from ..vector.copy import gsl_vector_complex_memcpy
from ..vector.vector import gsl_vector_complex_ptr, gsl_vector_get, gsl_vector_set
