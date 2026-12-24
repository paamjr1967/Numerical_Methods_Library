"""Translated from linalg/qr_uu.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot
from .._types import _gsl_matrix_view

def gsl_linalg_QR_UU_decomp(U, S, T):
    N = U.size1
    if N != U.size2:
        gsl_error('U matrix must be square', 20)
        return 20
    elif S.size1 != S.size2:
        gsl_error('S matrix must be square', 20)
        return 20
    elif N != S.size1:
        gsl_error('S and U must have same dimensions', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix has wrong dimensions', 19)
        return 19
    elif N == 1:
        T00 = gsl_matrix_ptr(T, 0, 0)
        U00 = gsl_matrix_ptr(U, 0, 0)
        S00 = gsl_matrix_ptr(S, 0, 0)
        T00[0][T00[1]] = qrtt_householder_transform(U00, S00)
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        U11 = gsl_matrix_submatrix(U, 0, 0, N1, N1)
        U12 = gsl_matrix_submatrix(U, 0, N1, N1, N2)
        U22 = gsl_matrix_submatrix(U, N1, N1, N2, N2)
        S11 = gsl_matrix_submatrix(S, 0, 0, N1, N1)
        S12 = gsl_matrix_submatrix(S, 0, N1, N1, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        m = _gsl_matrix_view()
        status = gsl_linalg_QR_UU_decomp(U11.matrix, S11.matrix, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, S12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, S11.matrix, T12.matrix)
        gsl_matrix_add(T12.matrix, U12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_matrix_sub(U12.matrix, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, 1.0, S11.matrix, T12.matrix)
        gsl_matrix_sub(S12.matrix, T12.matrix)
        m = gsl_matrix_submatrix(S, 0, N1, N, N2)
        status = gsl_linalg_QR_UZ_decomp(U22.matrix, m.matrix, T22.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, S12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, S11.matrix, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def gsl_linalg_QR_UU_lssolve(R, Y, T, b, x, work):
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
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_QR_UU_lssvx(R, Y, T, x, work)
        return status

def gsl_linalg_QR_UU_lssvx(R, Y, T, x, work):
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
        x1 = gsl_vector_subvector(x, 0, N)
        gsl_linalg_QR_UU_QTvec(Y, T, x, work)
        gsl_blas_dtrsv(121, 111, 131, R, x1.vector)
        return 0

def gsl_linalg_QR_UU_QTvec(Y, T, b, work):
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
        b1 = gsl_vector_subvector(b, 0, N)
        b2 = gsl_vector_subvector(b, N, N)
        gsl_vector_memcpy(work, b2.vector)
        gsl_blas_dtrmv(121, 112, 131, Y, work)
        gsl_vector_add(work, b1.vector)
        gsl_blas_dtrmv(121, 112, 131, T, work)
        gsl_vector_sub(b1.vector, work)
        gsl_blas_dtrmv(121, 111, 131, Y, work)
        gsl_vector_sub(b2.vector, work)
        return 0

def qrtt_householder_transform(v0, v1):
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
from ..blas.blas import gsl_blas_dtrmm, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.qr_uz import gsl_linalg_QR_UZ_decomp
from ..matrix.oper import gsl_matrix_add, gsl_matrix_sub
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.oper import gsl_vector_add, gsl_vector_sub
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
