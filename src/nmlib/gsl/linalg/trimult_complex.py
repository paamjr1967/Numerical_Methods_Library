"""Translated from linalg/trimult_complex.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_linalg_complex_tri_LHL(L):
    return triangular_multherm_L3(122, L)

def gsl_linalg_complex_tri_UL(LU):
    return triangular_mult_L3(121, LU)

def triangular_multherm_L2(Uplo, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        if not Uplo == 121:
            for i in range(N):
                Tii = gsl_matrix_complex_ptr(T, i, i)
                z0 = Tii[0][Tii[1]:Tii[1] + 2]
                if i < N - 1 & 18446744073709551615:
                    v = gsl_matrix_complex_subcolumn(T, i, i + 1, N - i - 1 & 18446744073709551615)
                    norm = gsl_blas_dznrm2(v.vector)
                    Tii[0][Tii[1]] = gsl_complex_abs2(Tii[0][Tii[1]:Tii[1] + 2]) + norm * norm
                    if i > 0:
                        w = gsl_matrix_complex_subrow(T, i, 0, i)
                        m = gsl_matrix_complex_submatrix(T, i + 1, 0, N - i - 1 & 18446744073709551615, i)
                        complex_conj_vector(w.vector)
                        gsl_blas_zgemv(113, gsl_complex_rect(1.0, 0.0), m.matrix, v.vector, z0, w.vector)
                        complex_conj_vector(w.vector)
                else:
                    w = gsl_matrix_complex_row(T, i)
                    gsl_blas_zdscal(z0[0], w.vector)
                Tii[0][Tii[1] + 1] = 0.0
        return 0

def triangular_multherm_L3(Uplo, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return triangular_multherm_L2(Uplo, T)
    else:
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        T11 = gsl_matrix_complex_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_complex_submatrix(T, 0, N1, N1, N2)
        T21 = gsl_matrix_complex_submatrix(T, N1, 0, N2, N1)
        T22 = gsl_matrix_complex_submatrix(T, N1, N1, N2, N2)
        status = triangular_multherm_L3(Uplo, T11.matrix)
        if status:
            return status
        if Uplo == 122:
            gsl_blas_zherk(Uplo, 113, 1.0, T21.matrix, 1.0, T11.matrix)
            gsl_blas_ztrmm(141, Uplo, 113, 131, gsl_complex_rect(1.0, 0.0), T22.matrix, T21.matrix)
        else:
            gsl_blas_zherk(Uplo, 111, 1.0, T12.matrix, 1.0, T11.matrix)
            gsl_blas_ztrmm(142, Uplo, 113, 131, gsl_complex_rect(1.0, 0.0), T22.matrix, T12.matrix)
        status = triangular_multherm_L3(Uplo, T22.matrix)
        if status:
            return status
        return 0

def triangular_mult_L2(Uplo, LU):
    N = LU.size1
    if N != LU.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        if N == 1:
            return 0
        if Uplo == 121:
            for i in range(N):
                Aii = gsl_matrix_complex_ptr(LU, i, i)
                Uii = Aii[0][Aii[1]:Aii[1] + 2]
                if i < N - 1 & 18446744073709551615:
                    lb = gsl_matrix_complex_subcolumn(LU, i, i + 1, N - i - 1 & 18446744073709551615)
                    ur = gsl_matrix_complex_subrow(LU, i, i + 1, N - i - 1 & 18446744073709551615)
                    dot = [0.0, 0.0]
                    gsl_blas_zdotu(lb.vector, ur.vector, (dot, 0))
                    Aii[0][Aii[1]:Aii[1] + 2] = gsl_complex_add(Aii[0][Aii[1]:Aii[1] + 2], dot)
                    if i > 0:
                        U_TR = gsl_matrix_complex_submatrix(LU, 0, i + 1, i, N - i - 1 & 18446744073709551615)
                        L_BL = gsl_matrix_complex_submatrix(LU, i + 1, 0, N - i - 1 & 18446744073709551615, i)
                        ut = gsl_matrix_complex_subcolumn(LU, i, 0, i)
                        ll = gsl_matrix_complex_subrow(LU, i, 0, i)
                        gsl_blas_zgemv(112, gsl_complex_rect(1.0, 0.0), L_BL.matrix, ur.vector, Uii, ll.vector)
                        gsl_blas_zgemv(111, gsl_complex_rect(1.0, 0.0), U_TR.matrix, lb.vector, gsl_complex_rect(1.0, 0.0), ut.vector)
                else:
                    v = gsl_matrix_complex_subrow(LU, i, 0, i)
                    gsl_blas_zscal(Uii, v.vector)
        return 0

def triangular_mult_L3(Uplo, A):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return triangular_mult_L2(Uplo, A)
    else:
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_complex_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_complex_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_complex_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_complex_submatrix(A, N1, N1, N2, N2)
        status = triangular_mult_L3(Uplo, A11.matrix)
        if status:
            return status
        if not Uplo == 122:
            gsl_blas_zgemm(111, 111, gsl_complex_rect(1.0, 0.0), A12.matrix, A21.matrix, gsl_complex_rect(1.0, 0.0), A11.matrix)
            gsl_blas_ztrmm(142, 122, 111, 132, gsl_complex_rect(1.0, 0.0), A22.matrix, A12.matrix)
            gsl_blas_ztrmm(141, 121, 111, 131, gsl_complex_rect(1.0, 0.0), A22.matrix, A21.matrix)
        status = triangular_mult_L3(Uplo, A22.matrix)
        if status:
            return status
        return 0

def complex_conj_vector(v):
    for i in range(v.size):
        vi = gsl_vector_complex_ptr(v, i)
        vi[0][vi[1] + 1] = -vi[0][vi[1] + 1]
from ..blas.blas import gsl_blas_dznrm2, gsl_blas_zdotu, gsl_blas_zdscal, gsl_blas_zgemm, gsl_blas_zgemv, gsl_blas_zherk, gsl_blas_zscal, gsl_blas_ztrmm
from ..complex.math import gsl_complex_abs2, gsl_complex_add
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_complex_ptr
from ..matrix.rowcol import gsl_matrix_complex_row, gsl_matrix_complex_subcolumn, gsl_matrix_complex_subrow
from ..matrix.submatrix import gsl_matrix_complex_submatrix
from ..vector.vector import gsl_vector_complex_ptr
