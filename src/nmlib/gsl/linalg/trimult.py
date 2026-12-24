"""Translated from linalg/trimult.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_view

def gsl_linalg_tri_LTL(L):
    return triangular_multsymm_L3(122, L)

def gsl_linalg_tri_UL(LU):
    return triangular_mult_L3(121, LU)

def triangular_multsymm_L2(Uplo, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        v1 = _gsl_vector_view()
        v2 = _gsl_vector_view()
        if not Uplo == 121:
            for i in range(N):
                Tii = T.data[0][T.data[1] + i * T.tda + i]
                if i < N - 1 & 18446744073709551615:
                    tmp = [0.0]
                    v1 = gsl_matrix_subcolumn(T, i, i, N - i & 18446744073709551615)
                    gsl_blas_ddot(v1.vector, v1.vector, (tmp, 0))
                    gsl_matrix_set(T, i, i, tmp[0])
                    if i > 0:
                        m = gsl_matrix_submatrix(T, i + 1, 0, N - i - 1 & 18446744073709551615, i)
                        v1 = gsl_matrix_subcolumn(T, i, i + 1, N - i - 1 & 18446744073709551615)
                        v2 = gsl_matrix_subrow(T, i, 0, i)
                        gsl_blas_dgemv(112, 1.0, m.matrix, v1.vector, Tii, v2.vector)
                else:
                    v1 = gsl_matrix_row(T, N - 1 & 18446744073709551615)
                    gsl_blas_dscal(Tii, v1.vector)
        return 0

def triangular_multsymm_L3(Uplo, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return triangular_multsymm_L2(Uplo, T)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T21 = gsl_matrix_submatrix(T, N1, 0, N2, N1)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        status = triangular_multsymm_L3(Uplo, T11.matrix)
        if status:
            return status
        if Uplo == 122:
            gsl_blas_dsyrk(Uplo, 112, 1.0, T21.matrix, 1.0, T11.matrix)
            gsl_blas_dtrmm(141, Uplo, 112, 131, 1.0, T22.matrix, T21.matrix)
        else:
            gsl_blas_dsyrk(Uplo, 111, 1.0, T12.matrix, 1.0, T11.matrix)
            gsl_blas_dtrmm(142, Uplo, 112, 131, 1.0, T22.matrix, T12.matrix)
        status = triangular_multsymm_L3(Uplo, T22.matrix)
        if status:
            return status
        return 0

def triangular_mult_L2(Uplo, A):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        if N == 1:
            return 0
        if Uplo == 121:
            for i in range(N):
                Aii = gsl_matrix_ptr(A, i, i)
                Uii = Aii[0][Aii[1]]
                if i < N - 1 & 18446744073709551615:
                    lb = gsl_matrix_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
                    ur = gsl_matrix_subrow(A, i, i + 1, N - i - 1 & 18446744073709551615)
                    tmp = [0.0]
                    gsl_blas_ddot(lb.vector, ur.vector, (tmp, 0))
                    Aii[0][Aii[1]] += tmp[0]
                    if i > 0:
                        U_TR = gsl_matrix_submatrix(A, 0, i + 1, i, N - i - 1 & 18446744073709551615)
                        L_BL = gsl_matrix_submatrix(A, i + 1, 0, N - i - 1 & 18446744073709551615, i)
                        ut = gsl_matrix_subcolumn(A, i, 0, i)
                        ll = gsl_matrix_subrow(A, i, 0, i)
                        gsl_blas_dgemv(112, 1.0, L_BL.matrix, ur.vector, Uii, ll.vector)
                        gsl_blas_dgemv(111, 1.0, U_TR.matrix, lb.vector, 1.0, ut.vector)
                else:
                    v = gsl_matrix_subrow(A, N - 1 & 18446744073709551615, 0, N - 1 & 18446744073709551615)
                    gsl_blas_dscal(Uii, v.vector)
        return 0

def triangular_mult_L3(Uplo, A):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return triangular_mult_L2(Uplo, A)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, N2, N2)
        status = triangular_mult_L3(Uplo, A11.matrix)
        if status:
            return status
        if not Uplo == 122:
            gsl_blas_dgemm(111, 111, 1.0, A12.matrix, A21.matrix, 1.0, A11.matrix)
            gsl_blas_dtrmm(142, 122, 111, 132, 1.0, A22.matrix, A12.matrix)
            gsl_blas_dtrmm(141, 121, 111, 131, 1.0, A22.matrix, A21.matrix)
        status = triangular_mult_L3(Uplo, A22.matrix)
        if status:
            return status
        return 0
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemm, gsl_blas_dgemv, gsl_blas_dscal, gsl_blas_dsyrk, gsl_blas_dtrmm
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.rowcol import gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_submatrix
