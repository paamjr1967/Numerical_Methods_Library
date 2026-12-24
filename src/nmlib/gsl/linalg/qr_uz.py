"""Translated from linalg/qr_uz.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot
from .._types import _gsl_matrix_view

def gsl_linalg_QR_UZ_decomp(S, A, T):
    M = A.size1
    N = S.size1
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
    elif N != S.size2:
        gsl_error('S matrix must be square', 20)
        return 20
    elif N != A.size2:
        gsl_error('S and A must have same number of columns', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix has wrong dimensions', 19)
        return 19
    elif M == N:
        return gsl_linalg_QR_UU_decomp(S, A, T)
    elif N == 1:
        T00 = gsl_matrix_ptr(T, 0, 0)
        S00 = gsl_matrix_ptr(S, 0, 0)
        v = gsl_matrix_column(A, 0)
        T00[0][T00[1]] = qrtz_householder_transform(S00, v.vector)
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        S11 = gsl_matrix_submatrix(S, 0, 0, N1, N1)
        S12 = gsl_matrix_submatrix(S, 0, N1, N1, N2)
        S22 = gsl_matrix_submatrix(S, N1, N1, N2, N2)
        A1 = gsl_matrix_submatrix(A, 0, 0, M - N & 18446744073709551615, N1)
        A2 = gsl_matrix_submatrix(A, 0, N1, M - N & 18446744073709551615, N2)
        U11 = gsl_matrix_submatrix(A, M - N & 18446744073709551615, 0, N1, N1)
        U12 = gsl_matrix_submatrix(A, M - N & 18446744073709551615, N1, N1, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        m = _gsl_matrix_view()
        m = gsl_matrix_submatrix(A, 0, 0, M - N2 & 18446744073709551615, N1)
        status = gsl_linalg_QR_UZ_decomp(S11.matrix, m.matrix, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, U12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, U11.matrix, T12.matrix)
        gsl_matrix_add(T12.matrix, S12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_blas_dgemm(111, 111, -1.0, A1.matrix, T12.matrix, 1.0, A2.matrix)
        gsl_blas_dgemm(111, 111, -1.0, U11.matrix, T12.matrix, 1.0, U12.matrix)
        gsl_matrix_sub(S12.matrix, T12.matrix)
        m = gsl_matrix_submatrix(A, 0, N1, M, N2)
        status = gsl_linalg_QR_UZ_decomp(S22.matrix, m.matrix, T22.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, U12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, U11.matrix, T12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def qrtz_householder_transform(v0, v):
    xnorm = gsl_blas_dnrm2(v)
    if xnorm == 0.0:
        return 0.0
    alpha = v0[0][v0[1]]
    beta = -(1 if alpha >= 0.0 else -1) * _hypot(alpha, xnorm)
    tau = (beta - alpha) / beta if beta else _fdiv(beta - alpha, beta)
    s = alpha - beta
    if abs(s) > 2.2250738585072014e-308:
        gsl_blas_dscal(1.0 / s if s else _fdiv(1.0, s), v)
        v0[0][v0[1]] = beta
    else:
        gsl_blas_dscal(2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s), v)
        gsl_blas_dscal(4503599627370496.0, v)
        v0[0][v0[1]] = beta
    return tau
from ..blas.blas import gsl_blas_dgemm, gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_dtrmm
from .._err import gsl_error
from ..linalg.qr_uu import gsl_linalg_QR_UU_decomp
from ..matrix.oper import gsl_matrix_add, gsl_matrix_sub
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.submatrix import gsl_matrix_submatrix
