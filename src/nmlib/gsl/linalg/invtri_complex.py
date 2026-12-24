"""Translated from linalg/invtri_complex.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_linalg_complex_tri_invert(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        status = triangular_singular(T)
        if status:
            return status
        return complex_tri_invert_L3(Uplo, Diag, T)

def complex_tri_invert_L2(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    else:
        if Uplo == 121:
            for i in range(N):
                Tii = gsl_matrix_complex_ptr(T, i, i)
                aii = [0.0, 0.0]
                if Diag == 131:
                    Tii[0][Tii[1]:Tii[1] + 2] = gsl_complex_inverse(Tii[0][Tii[1]:Tii[1] + 2])
                    aii[0] = -Tii[0][Tii[1]]
                    aii[1] = -Tii[0][Tii[1] + 1]
                else:
                    aii = gsl_complex_rect(-1.0, 0.0)
                if i > 0:
                    m = gsl_matrix_complex_submatrix(T, 0, 0, i, i)
                    v = gsl_matrix_complex_subcolumn(T, i, 0, i)
                    gsl_blas_ztrmv(121, 111, Diag, m.matrix, v.vector)
                    gsl_blas_zscal(aii, v.vector)
        else:
            for i in range(N):
                j = N - i - 1 & 18446744073709551615
                Tjj = gsl_matrix_complex_ptr(T, j, j)
                ajj = [0.0, 0.0]
                if Diag == 131:
                    Tjj[0][Tjj[1]:Tjj[1] + 2] = gsl_complex_inverse(Tjj[0][Tjj[1]:Tjj[1] + 2])
                    ajj[0] = -Tjj[0][Tjj[1]]
                    ajj[1] = -Tjj[0][Tjj[1] + 1]
                else:
                    ajj = gsl_complex_rect(-1.0, 0.0)
                if j < N - 1 & 18446744073709551615:
                    m = gsl_matrix_complex_submatrix(T, j + 1, j + 1, N - j - 1 & 18446744073709551615, N - j - 1 & 18446744073709551615)
                    v = gsl_matrix_complex_subcolumn(T, j, j + 1, N - j - 1 & 18446744073709551615)
                    gsl_blas_ztrmv(122, 111, Diag, m.matrix, v.vector)
                    gsl_blas_zscal(ajj, v.vector)
        return 0

def complex_tri_invert_L3(Uplo, Diag, T):
    N = T.size1
    if N != T.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N <= 24:
        return complex_tri_invert_L2(Uplo, Diag, T)
    else:
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        T11 = gsl_matrix_complex_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_complex_submatrix(T, 0, N1, N1, N2)
        T21 = gsl_matrix_complex_submatrix(T, N1, 0, N2, N1)
        T22 = gsl_matrix_complex_submatrix(T, N1, N1, N2, N2)
        status = complex_tri_invert_L3(Uplo, Diag, T11.matrix)
        if status:
            return status
        if Uplo == 122:
            gsl_blas_ztrmm(142, Uplo, 111, Diag, gsl_complex_rect(-1.0, 0.0), T11.matrix, T21.matrix)
            gsl_blas_ztrsm(141, Uplo, 111, Diag, gsl_complex_rect(1.0, 0.0), T22.matrix, T21.matrix)
        else:
            gsl_blas_ztrmm(141, Uplo, 111, Diag, gsl_complex_rect(-1.0, 0.0), T11.matrix, T12.matrix)
            gsl_blas_ztrsm(142, Uplo, 111, Diag, gsl_complex_rect(1.0, 0.0), T22.matrix, T12.matrix)
        status = complex_tri_invert_L3(Uplo, Diag, T22.matrix)
        if status:
            return status
        return 0

def triangular_singular(T):
    for i in range(T.size1):
        z = gsl_matrix_complex_get(T, i, i)
        if z[0] == 0.0 and z[1] == 0.0:
            return 21
    return 0
from ..blas.blas import gsl_blas_zscal, gsl_blas_ztrmm, gsl_blas_ztrmv, gsl_blas_ztrsm
from ..complex.math import gsl_complex_inverse
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_ptr
from ..matrix.rowcol import gsl_matrix_complex_subcolumn
from ..matrix.submatrix import gsl_matrix_complex_submatrix
