"""Translated from linalg/invtri.c of the GNU Scientific Library 2.9.
Copyright (C) 2016, 2017, 2018, 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import _gsl_matrix_view, _gsl_vector_view

def gsl_linalg_tri_invert(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        status = triangular_singular(T)
        if status:
            return status
        return triangular_inverse_L3(Uplo, Diag, T)

def triangular_inverse_L2(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        m = _gsl_matrix_view()
        v = _gsl_vector_view()
        if Uplo == 121:
            for i in range(N):
                if Diag == 131:
                    Tii = gsl_matrix_ptr(T, i, i)
                    Tii[0][Tii[1]] = _fdiv(1.0, Tii[0][Tii[1]])
                    aii = -Tii[0][Tii[1]]
                else:
                    aii = -1.0
                if i > 0:
                    m = gsl_matrix_submatrix(T, 0, 0, i, i)
                    v = gsl_matrix_subcolumn(T, i, 0, i)
                    gsl_blas_dtrmv(121, 111, Diag, m.matrix, v.vector)
                    gsl_blas_dscal(aii, v.vector)
        else:
            for i in range(N):
                j = N - i - 1 & 18446744073709551615
                if Diag == 131:
                    Tjj = gsl_matrix_ptr(T, j, j)
                    Tjj[0][Tjj[1]] = _fdiv(1.0, Tjj[0][Tjj[1]])
                    ajj = -Tjj[0][Tjj[1]]
                else:
                    ajj = -1.0
                if j < N - 1 & 18446744073709551615:
                    m = gsl_matrix_submatrix(T, j + 1, j + 1, N - j - 1 & 18446744073709551615, N - j - 1 & 18446744073709551615)
                    v = gsl_matrix_subcolumn(T, j, j + 1, N - j - 1 & 18446744073709551615)
                    gsl_blas_dtrmv(122, 111, Diag, m.matrix, v.vector)
                    gsl_blas_dscal(ajj, v.vector)
        return 0

def triangular_inverse_L3(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return triangular_inverse_L2(Uplo, Diag, T)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T21 = gsl_matrix_submatrix(T, N1, 0, N2, N1)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        status = triangular_inverse_L3(Uplo, Diag, T11.matrix)
        if status:
            return status
        if Uplo == 122:
            gsl_blas_dtrmm(142, Uplo, 111, Diag, -1.0, T11.matrix, T21.matrix)
            gsl_blas_dtrsm(141, Uplo, 111, Diag, 1.0, T22.matrix, T21.matrix)
        else:
            gsl_blas_dtrmm(141, Uplo, 111, Diag, -1.0, T11.matrix, T12.matrix)
            gsl_blas_dtrsm(142, Uplo, 111, Diag, 1.0, T22.matrix, T12.matrix)
        status = triangular_inverse_L3(Uplo, Diag, T22.matrix)
        if status:
            return status
        return 0

def triangular_singular(T):
    for i in range(T.size1):
        Tii = T.data[0][T.data[1] + i * T.tda + i]
        if Tii == 0.0:
            return 21
    return 0

def gsl_linalg_tri_upper_invert(T):
    status = triangular_singular(T)
    if status:
        return status
    return triangular_inverse_L3(121, 131, T)

def gsl_linalg_tri_lower_invert(T):
    status = triangular_singular(T)
    if status:
        return status
    return triangular_inverse_L3(122, 131, T)

def gsl_linalg_tri_upper_unit_invert(T):
    status = triangular_singular(T)
    if status:
        return status
    return triangular_inverse_L3(121, 132, T)

def gsl_linalg_tri_lower_unit_invert(T):
    status = triangular_singular(T)
    if status:
        return status
    return triangular_inverse_L3(122, 132, T)
from ..blas.blas import gsl_blas_dscal, gsl_blas_dtrmm, gsl_blas_dtrmv, gsl_blas_dtrsm
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr
from ..matrix.rowcol import gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_submatrix
