"""Translated from linalg/qr_ud.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot
from .._types import _gsl_matrix_view

def gsl_linalg_QR_UD_decomp(U, D, Y, T):
    N = U.size1
    if N != U.size2:
        gsl_error('U matrix must be square', 20)
        return 20
    elif D.size != N:
        gsl_error('D matrix does not match dimensions of U', 19)
        return 19
    elif Y.size1 != Y.size2:
        gsl_error('Y matrix must be square', 20)
        return 20
    elif Y.size1 != N:
        gsl_error('Y matrix does not match dimensions of U', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix has wrong dimensions', 19)
        return 19
    elif N == 1:
        T00 = gsl_matrix_ptr(T, 0, 0)
        U00 = gsl_matrix_ptr(U, 0, 0)
        Y00 = gsl_matrix_ptr(Y, 0, 0)
        Y00[0][Y00[1]] = D.data[0][D.data[1] + 0 * D.stride]
        T00[0][T00[1]] = qrtd_householder_transform(U00, Y00)
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        U11 = gsl_matrix_submatrix(U, 0, 0, N1, N1)
        U12 = gsl_matrix_submatrix(U, 0, N1, N1, N2)
        U22 = gsl_matrix_submatrix(U, N1, N1, N2, N2)
        D1 = gsl_vector_const_subvector(D, 0, N1)
        D2 = gsl_vector_const_subvector(D, N1, N2)
        Y11 = gsl_matrix_submatrix(Y, 0, 0, N1, N1)
        Y12 = gsl_matrix_submatrix(Y, 0, N1, N1, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        m = _gsl_matrix_view()
        status = gsl_linalg_QR_UD_decomp(U11.matrix, D1.vector, Y11.matrix, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, U12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_matrix_sub(U12.matrix, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, Y11.matrix, T12.matrix)
        gsl_matrix_memcpy(Y12.matrix, T12.matrix)
        m = gsl_matrix_submatrix(Y, 0, N1, N, N2)
        status = aux_QR_TRD_decomp(U22.matrix, m.matrix, D2.vector, T22.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, Y12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, Y11.matrix, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def gsl_linalg_QR_UD_lssolve(R, Y, T, b, x, work):
    N = R.size1
    M = 2 * N
    if R.size2 != N:
        gsl_error('R matrix must be square', 20)
        return 20
    elif Y.size1 != Y.size2:
        gsl_error('Y matrix must be square', 20)
        return 20
    elif Y.size1 != N:
        gsl_error('Y and R must have same dimensions', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif M != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif N != work.size:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        return gsl_linalg_QR_UU_lssolve(R, Y, T, b, x, work)

def gsl_linalg_QR_UD_lssvx(R, Y, T, x, work):
    N = R.size1
    M = 2 * N
    if R.size2 != N:
        gsl_error('R matrix must be square', 20)
        return 20
    elif Y.size1 != Y.size2:
        gsl_error('Y matrix must be square', 20)
        return 20
    elif Y.size1 != N:
        gsl_error('Y and R must have same dimensions', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif M != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif N != work.size:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        return gsl_linalg_QR_UU_lssvx(R, Y, T, x, work)

def gsl_linalg_QR_UD_QTvec(Y, T, b, work):
    N = Y.size1
    M = 2 * N
    if Y.size2 != N:
        gsl_error('Y matrix must be square', 20)
        return 20
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif b.size != M:
        gsl_error('b vector must have length M', 19)
        return 19
    elif work.size != N:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        return gsl_linalg_QR_UU_QTvec(Y, T, b, work)

def aux_QR_TRD_decomp(U, A, D, T):
    N = U.size1
    if N != U.size2:
        gsl_error('U matrix must be square', 20)
        return 20
    elif A.size1 <= N:
        gsl_error('A matrix must have > N rows', 19)
        return 19
    elif D.size != N:
        gsl_error('D matrix does not match dimensions of U', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix has wrong dimensions', 19)
        return 19
    elif N == 1:
        M = A.size1 - N & 18446744073709551615
        T00 = gsl_matrix_ptr(T, 0, 0)
        U00 = gsl_matrix_ptr(U, 0, 0)
        v = gsl_matrix_subcolumn(A, 0, 0, M)
        D00 = gsl_matrix_ptr(A, M, 0)
        D00[0][D00[1]] = D.data[0][D.data[1] + 0 * D.stride]
        T00[0][T00[1]] = qrtrd_householder_transform(U00, v.vector, D00)
        return 0
    else:
        M = A.size1 - N & 18446744073709551615
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        U11 = gsl_matrix_submatrix(U, 0, 0, N1, N1)
        U12 = gsl_matrix_submatrix(U, 0, N1, N1, N2)
        U22 = gsl_matrix_submatrix(U, N1, N1, N2, N2)
        A1 = gsl_matrix_submatrix(A, 0, 0, M, N1)
        A2 = gsl_matrix_submatrix(A, 0, N1, M, N2)
        D1 = gsl_vector_const_subvector(D, 0, N1)
        D2 = gsl_vector_const_subvector(D, N1, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        Y41 = gsl_matrix_submatrix(A, M, 0, N1, N1)
        Y42 = gsl_matrix_submatrix(A, M, N1, N1, N2)
        m = _gsl_matrix_view()
        m = gsl_matrix_submatrix(A, 0, 0, M + N1, N1)
        status = aux_QR_TRD_decomp(U11.matrix, m.matrix, D1.vector, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, U12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_matrix_sub(U12.matrix, T12.matrix)
        gsl_blas_dgemm(111, 111, -1.0, A1.matrix, T12.matrix, 1.0, A2.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, Y41.matrix, T12.matrix)
        gsl_matrix_memcpy(Y42.matrix, T12.matrix)
        m = gsl_matrix_submatrix(A, 0, N1, M + N, N2)
        status = aux_QR_TRD_decomp(U22.matrix, m.matrix, D2.vector, T22.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, Y42.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, Y41.matrix, T12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def qrtd_householder_transform(v0, v1):
    xnorm = abs(v1[0][v1[1]])
    if xnorm == 0.0:
        return 0.0
    alpha = v0[0][v0[1]]
    beta = -(1 if alpha >= 0.0 else -1) * _hypot(alpha, xnorm)
    tau = (beta - alpha) / beta if beta else _fdiv(beta - alpha, beta)
    s = alpha - beta
    if abs(s) > 2.2250738585072014e-308:
        v1[0][v1[1]] = v1[0][v1[1]] / s if s else _fdiv(v1[0][v1[1]], s)
        v0[0][v0[1]] = beta
    else:
        v1[0][v1[1]] *= 2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s)
        v1[0][v1[1]] = v1[0][v1[1]] / 2.220446049250313e-16
        v0[0][v0[1]] = beta
    return tau

def qrtrd_householder_transform(v0, v, d):
    xnorm = gsl_blas_dnrm2(v)
    xnorm = gsl_hypot(xnorm, d[0][d[1]])
    if xnorm == 0.0:
        return 0.0
    alpha = v0[0][v0[1]]
    beta = -(1 if alpha >= 0.0 else -1) * _hypot(alpha, xnorm)
    tau = (beta - alpha) / beta if beta else _fdiv(beta - alpha, beta)
    s = alpha - beta
    if abs(s) > 2.2250738585072014e-308:
        gsl_blas_dscal(1.0 / s if s else _fdiv(1.0, s), v)
        d[0][d[1]] = d[0][d[1]] / s if s else _fdiv(d[0][d[1]], s)
        v0[0][v0[1]] = beta
    else:
        gsl_blas_dscal(2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s), v)
        gsl_blas_dscal(4503599627370496.0, v)
        d[0][d[1]] *= 2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s)
        d[0][d[1]] = d[0][d[1]] / 2.220446049250313e-16
        v0[0][v0[1]] = beta
    return tau
from ..blas.blas import gsl_blas_dgemm, gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_dtrmm
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.qr_uu import gsl_linalg_QR_UU_QTvec, gsl_linalg_QR_UU_lssolve, gsl_linalg_QR_UU_lssvx
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.oper import gsl_matrix_sub
from ..matrix.rowcol import gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.subvector import gsl_vector_const_subvector
from ..vector.vector import gsl_vector_get
