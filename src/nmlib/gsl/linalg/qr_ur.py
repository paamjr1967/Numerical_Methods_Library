"""Translated from linalg/qr_ur.c of the GNU Scientific Library 2.9.
Copyright (C) 2019, 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot

def gsl_linalg_QR_UR_decomp(S, A, T):
    M = A.size1
    N = S.size1
    if N != S.size2:
        gsl_error('S matrix must be square', 20)
        return 20
    elif N != A.size2:
        gsl_error('S and A have different number of columns', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix has wrong dimensions', 19)
        return 19
    elif N == 1:
        T00 = gsl_matrix_ptr(T, 0, 0)
        S00 = gsl_matrix_ptr(S, 0, 0)
        v = gsl_matrix_column(A, 0)
        T00[0][T00[1]] = qrtr_householder_transform(S00, v.vector)
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        S11 = gsl_matrix_submatrix(S, 0, 0, N1, N1)
        S12 = gsl_matrix_submatrix(S, 0, N1, N1, N2)
        S22 = gsl_matrix_submatrix(S, N1, N1, N2, N2)
        A1 = gsl_matrix_submatrix(A, 0, 0, M, N1)
        A2 = gsl_matrix_submatrix(A, 0, N1, M, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        status = gsl_linalg_QR_UR_decomp(S11.matrix, A1.matrix, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, S12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_blas_dgemm(111, 111, -1.0, A1.matrix, T12.matrix, 1.0, A2.matrix)
        gsl_matrix_sub(S12.matrix, T12.matrix)
        status = gsl_linalg_QR_UR_decomp(S22.matrix, A2.matrix, T22.matrix)
        if status:
            return status
        gsl_blas_dgemm(112, 111, 1.0, A1.matrix, A2.matrix, 0.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def gsl_linalg_QR_UR_lssolve(R, Y, T, b, x, work):
    N = R.size1
    M = Y.size1
    if R.size2 != N:
        gsl_error('R matrix must be square', 20)
        return 20
    elif Y.size2 != N:
        gsl_error('Y matrix must have N columns', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif N + M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif N + M != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif N != work.size:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_QR_UR_lssvx(R, Y, T, x, work)
        return status

def gsl_linalg_QR_UR_lssvx(R, Y, T, x, work):
    N = R.size1
    M = Y.size1
    if R.size2 != N:
        gsl_error('R matrix must be square', 20)
        return 20
    elif Y.size2 != N:
        gsl_error('Y matrix must have N columns', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif N + M != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif N != work.size:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        x1 = gsl_vector_subvector(x, 0, N)
        gsl_linalg_QR_UR_QTvec(Y, T, x, work)
        gsl_blas_dtrsv(121, 111, 131, R, x1.vector)
        return 0

def gsl_linalg_QR_UR_QTvec(Y, T, b, work):
    M = Y.size1
    N = Y.size2
    if T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif b.size != M + N:
        gsl_error('b vector must have length M+N', 19)
        return 19
    elif work.size != N:
        gsl_error('workspace must be length N', 19)
        return 19
    else:
        b1 = gsl_vector_subvector(b, 0, N)
        b2 = gsl_vector_subvector(b, N, M)
        gsl_blas_dgemv(112, 1.0, Y, b2.vector, 0.0, work)
        gsl_vector_add(work, b1.vector)
        gsl_blas_dtrmv(121, 112, 131, T, work)
        gsl_vector_sub(b1.vector, work)
        gsl_blas_dgemv(111, -1.0, Y, work, 1.0, b2.vector)
        return 0

def qrtr_householder_transform(v0, v):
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
from ..blas.blas import gsl_blas_dgemm, gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_dtrmm, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.oper import gsl_matrix_sub
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.oper import gsl_vector_add, gsl_vector_sub
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
