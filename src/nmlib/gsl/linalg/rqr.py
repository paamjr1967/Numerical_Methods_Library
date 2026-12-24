"""Translated from linalg/rqr.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken, Julien Langou
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_matrix_view, _gsl_vector_view

def gsl_linalg_QR_decomp_r(A, T):
    M = A.size1
    N = A.size2
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
    elif T.size1 != T.size2:
        gsl_error('T matrix must be square', 20)
        return 20
    elif T.size1 != N:
        gsl_error('T matrix does not match dimensions of A', 19)
        return 19
    elif N == 1:
        T00 = gsl_matrix_ptr(T, 0, 0)
        v = gsl_matrix_column(A, 0)
        T00[0][T00[1]] = gsl_linalg_householder_transform(v.vector)
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        M2 = M - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_submatrix(A, N1, 0, M2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, M2, N2)
        T11 = gsl_matrix_submatrix(T, 0, 0, N1, N1)
        T12 = gsl_matrix_submatrix(T, 0, N1, N1, N2)
        T22 = gsl_matrix_submatrix(T, N1, N1, N2, N2)
        m = _gsl_matrix_view()
        m = gsl_matrix_submatrix(A, 0, 0, M, N1)
        status = gsl_linalg_QR_decomp_r(m.matrix, T11.matrix)
        if status:
            return status
        gsl_matrix_memcpy(T12.matrix, A12.matrix)
        gsl_blas_dtrmm(141, 122, 112, 132, 1.0, A11.matrix, T12.matrix)
        gsl_blas_dgemm(112, 111, 1.0, A21.matrix, A22.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T11.matrix, T12.matrix)
        gsl_blas_dgemm(111, 111, -1.0, A21.matrix, T12.matrix, 1.0, A22.matrix)
        gsl_blas_dtrmm(141, 122, 111, 132, 1.0, A11.matrix, T12.matrix)
        gsl_matrix_sub(A12.matrix, T12.matrix)
        status = gsl_linalg_QR_decomp_r(A22.matrix, T22.matrix)
        if status:
            return status
        m = gsl_matrix_submatrix(A21.matrix, 0, 0, N2, N1)
        gsl_matrix_transpose_memcpy(T12.matrix, m.matrix)
        m = gsl_matrix_submatrix(A, N1, N1, N2, N2)
        gsl_blas_dtrmm(142, 122, 111, 132, 1.0, m.matrix, T12.matrix)
        if M > N:
            V31 = gsl_matrix_submatrix(A, N, 0, M - N & 18446744073709551615, N1)
            V32 = gsl_matrix_submatrix(A, N, N1, M - N & 18446744073709551615, N2)
            gsl_blas_dgemm(112, 111, 1.0, V31.matrix, V32.matrix, 1.0, T12.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T11.matrix, T12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, 1.0, T22.matrix, T12.matrix)
        return 0

def gsl_linalg_QR_solve_r(QR, T, b, x):
    N = QR.size2
    if QR.size1 != N:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif T.size1 != QR.size1 or T.size2 != QR.size2:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif N != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrmv(122, 112, 132, QR, x)
        gsl_blas_dtrmv(121, 112, 131, T, x)
        gsl_blas_dtrmv(122, 111, 132, QR, x)
        for i in range(N):
            xi = gsl_vector_ptr(x, i)
            bi = b.data[0][b.data[1] + i * b.stride]
            xi[0][xi[1]] = bi - xi[0][xi[1]]
        gsl_blas_dtrsv(121, 111, 131, QR, x)
        return 0

def gsl_linalg_QR_lssolve_r(QR, T, b, x, work):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('QR matrix must have M >= N', 19)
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
        gsl_error('matrix size must match work size', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        x1 = gsl_vector_subvector(x, 0, N)
        gsl_vector_memcpy(x, b)
        gsl_linalg_QR_QTvec_r(QR, T, x, work)
        gsl_blas_dtrsv(121, 111, 131, R.matrix, x1.vector)
        return 0

def gsl_linalg_QR_lssolvem_r(QR, T, B, X, work):
    M = QR.size1
    N = QR.size2
    nrhs = B.size2
    if M < N:
        gsl_error('QR matrix must have M >= N', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif M != B.size1:
        gsl_error('matrix size must match B size1', 19)
        return 19
    elif X.size1 != M or X.size2 != nrhs:
        gsl_error('B and X matrices do not match', 19)
        return 19
    elif work.size1 != N or work.size2 != nrhs:
        gsl_error('work matrix has wrong dimensions', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        X1 = gsl_matrix_submatrix(X, 0, 0, N, nrhs)
        gsl_matrix_memcpy(X, B)
        gsl_linalg_QR_QTmat_r(QR, T, X, work)
        gsl_blas_dtrsm(141, 121, 111, 131, 1.0, R.matrix, X1.matrix)
        return 0

def gsl_linalg_QR_unpack_r(QR, T, Q, R):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
    elif Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be M-by-M', 19)
        return 19
    elif R.size1 != N or R.size2 != N:
        gsl_error('R matrix must be N-by-N', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    else:
        RV = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        Q1 = gsl_matrix_submatrix(Q, 0, 0, M, N)
        m = _gsl_matrix_view()
        m = gsl_matrix_submatrix(Q, 0, 0, N, N)
        gsl_matrix_tricpy(121, 131, m.matrix, T)
        gsl_matrix_tricpy(122, 132, m.matrix, RV.matrix)
        if M > N:
            tmp = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
            m = gsl_matrix_submatrix(Q, N, 0, M - N & 18446744073709551615, N)
            gsl_matrix_memcpy(m.matrix, tmp.matrix)
        unpack_Q1(Q1.matrix)
        if M > N:
            Q2 = gsl_matrix_submatrix(Q, 0, N, M, M - N & 18446744073709551615)
            unpack_Q2(QR, T, Q2.matrix)
        gsl_matrix_tricpy(121, 131, R, RV.matrix)
        return 0

def gsl_linalg_QR_QTvec_r(QR, T, b, work):
    M = QR.size1
    N = QR.size2
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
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
        V1 = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        b1 = gsl_vector_subvector(b, 0, N)
        b2 = _gsl_vector_view()
        gsl_vector_memcpy(work, b1.vector)
        gsl_blas_dtrmv(122, 112, 132, V1.matrix, work)
        if M > N:
            V2 = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
            b2 = gsl_vector_subvector(b, N, M - N & 18446744073709551615)
            gsl_blas_dgemv(112, 1.0, V2.matrix, b2.vector, 1.0, work)
        gsl_blas_dtrmv(121, 112, 131, T, work)
        if M > N:
            V2 = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
            gsl_blas_dgemv(111, -1.0, V2.matrix, work, 1.0, b2.vector)
        gsl_blas_dtrmv(122, 111, 132, V1.matrix, work)
        gsl_vector_sub(b1.vector, work)
        return 0

def gsl_linalg_QR_QTmat_r(QR, T, B, work):
    M = QR.size1
    N = QR.size2
    K = B.size2
    if M < N:
        gsl_error('M must be >= N', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif B.size1 != M:
        gsl_error('B matrix must have M rows', 19)
        return 19
    elif work.size1 != N or work.size2 != K:
        gsl_error('workspace must be N-by-K', 19)
        return 19
    else:
        V1 = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        B1 = gsl_matrix_submatrix(B, 0, 0, N, K)
        B2 = _gsl_matrix_view()
        gsl_matrix_memcpy(work, B1.matrix)
        gsl_blas_dtrmm(141, 122, 112, 132, 1.0, V1.matrix, work)
        if M > N:
            V2 = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
            B2 = gsl_matrix_submatrix(B, N, 0, M - N & 18446744073709551615, K)
            gsl_blas_dgemm(112, 111, 1.0, V2.matrix, B2.matrix, 1.0, work)
        gsl_blas_dtrmm(141, 121, 112, 131, 1.0, T, work)
        if M > N:
            V2 = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
            gsl_blas_dgemm(111, 111, -1.0, V2.matrix, work, 1.0, B2.matrix)
        gsl_blas_dtrmm(141, 122, 111, 132, 1.0, V1.matrix, work)
        gsl_matrix_sub(B1.matrix, work)
        return 0

def unpack_Q1(Q):
    M = Q.size1
    N = Q.size2
    Q1 = gsl_matrix_submatrix(Q, 0, 0, N, N)
    diag = gsl_matrix_diagonal(Q1.matrix)
    status = aux_ULT(Q1.matrix, Q1.matrix)
    if status:
        return status
    if M > N:
        V2 = gsl_matrix_submatrix(Q, N, 0, M - N & 18446744073709551615, N)
        gsl_blas_dtrmm(142, 121, 111, 131, -1.0, Q1.matrix, V2.matrix)
    status = aux_mLU(Q1.matrix)
    if status:
        return status
    gsl_vector_add_constant(diag.vector, 1.0)
    return 0

def unpack_Q2(QR, T, Q):
    M = QR.size1
    N = QR.size2
    if M <= N:
        gsl_error('M must be > N', 19)
        return 19
    elif T.size1 != N or T.size2 != N:
        gsl_error('T matrix must be N-by-N', 19)
        return 19
    elif Q.size1 != M or Q.size2 != M - N & 18446744073709551615:
        gsl_error('Q matrix must be M-by-(M-N)', 19)
        return 19
    else:
        V1 = gsl_matrix_const_submatrix(QR, 0, 0, N, N)
        V2 = gsl_matrix_const_submatrix(QR, N, 0, M - N & 18446744073709551615, N)
        Q1 = gsl_matrix_submatrix(Q, 0, 0, N, M - N & 18446744073709551615)
        Q2 = gsl_matrix_submatrix(Q, N, 0, M - N & 18446744073709551615, M - N & 18446744073709551615)
        diag = gsl_matrix_diagonal(Q2.matrix)
        gsl_matrix_transpose_memcpy(Q1.matrix, V2.matrix)
        gsl_blas_dtrmm(141, 121, 111, 131, -1.0, T, Q1.matrix)
        gsl_blas_dgemm(111, 111, 1.0, V2.matrix, Q1.matrix, 0.0, Q2.matrix)
        gsl_vector_add_constant(diag.vector, 1.0)
        gsl_blas_dtrmm(141, 122, 111, 132, 1.0, V1.matrix, Q1.matrix)
        return 0

def aux_ULT(L, U):
    N = L.size1
    if N != L.size2:
        gsl_error('L matrix must be square', 20)
        return 20
    elif U.size1 != N or U.size2 != N:
        gsl_error('U matrix must be same size as L', 19)
        return 19
    elif N == 1:
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        L11 = gsl_matrix_const_submatrix(L, 0, 0, N1, N1)
        L21 = gsl_matrix_const_submatrix(L, N1, 0, N2, N1)
        L22 = gsl_matrix_const_submatrix(L, N1, N1, N2, N2)
        U11 = gsl_matrix_submatrix(U, 0, 0, N1, N1)
        U12 = gsl_matrix_submatrix(U, 0, N1, N1, N2)
        U22 = gsl_matrix_submatrix(U, N1, N1, N2, N2)
        gsl_blas_dtrmm(142, 122, 112, 132, 1.0, L22.matrix, U12.matrix)
        status = aux_ApUBT(U11.matrix, L21.matrix, U12.matrix)
        if status:
            return status
        status = aux_ULT(L11.matrix, U11.matrix)
        if status:
            return status
        status = aux_ULT(L22.matrix, U22.matrix)
        if status:
            return status
        return 0

def aux_mLU(A):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N == 1:
        A00 = gsl_matrix_ptr(A, 0, 0)
        A00[0][A00[1]] = -A00[0][A00[1]]
        return 0
    else:
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, N2, N2)
        status = aux_mLU(A22.matrix)
        if status:
            return status
        gsl_blas_dgemm(111, 111, -1.0, A21.matrix, A12.matrix, 1.0, A22.matrix)
        gsl_blas_dtrmm(141, 122, 111, 132, -1.0, A11.matrix, A12.matrix)
        gsl_blas_dtrmm(142, 121, 111, 131, -1.0, A11.matrix, A21.matrix)
        status = aux_mLU(A11.matrix)
        if status:
            return status
        return 0

def aux_ApUBT(U, B, A):
    M = A.size1
    N = A.size2
    if U.size1 != M or U.size2 != M:
        gsl_error('U matrix has wrong dimensions', 19)
        return 19
    elif B.size1 != N or B.size2 != M:
        gsl_error('B matrix has wrong dimensions', 19)
        return 19
    elif M == 1 and N == 1:
        aptr = gsl_matrix_ptr(A, 0, 0)
        uptr = gsl_matrix_const_ptr(U, 0, 0)
        bptr = gsl_matrix_const_ptr(B, 0, 0)
        aptr[0][aptr[1]] += uptr[0][uptr[1]] * bptr[0][bptr[1]]
        return 0
    elif M == 1:
        U00 = U.data[0][U.data[1] + 0 * U.tda + 0]
        v = gsl_matrix_row(A, 0)
        w = gsl_matrix_const_column(B, 0)
        gsl_blas_daxpy(U00, w.vector, v.vector)
        return 0
    elif N == 1:
        M1 = M // 2
        M2 = M - M1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, M1, 1)
        A21 = gsl_matrix_submatrix(A, M1, 0, M2, 1)
        a1 = gsl_matrix_subcolumn(A, 0, 0, M1)
        U11 = gsl_matrix_const_submatrix(U, 0, 0, M1, M1)
        U12 = gsl_matrix_const_submatrix(U, 0, M1, M1, M2)
        U22 = gsl_matrix_const_submatrix(U, M1, M1, M2, M2)
        B11 = gsl_matrix_const_submatrix(B, 0, 0, 1, M1)
        B12 = gsl_matrix_const_submatrix(B, 0, M1, 1, M2)
        b2 = gsl_matrix_const_subrow(B, 0, M1, M2)
        gsl_blas_dgemv(111, 1.0, U12.matrix, b2.vector, 1.0, a1.vector)
        status = aux_ApUBT(U11.matrix, B11.matrix, A11.matrix)
        if status:
            return status
        status = aux_ApUBT(U22.matrix, B12.matrix, A21.matrix)
        if status:
            return status
        return 0
    else:
        M1 = M // 2
        M2 = M - M1 & 18446744073709551615
        N1 = N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, M1, N1)
        A12 = gsl_matrix_submatrix(A, 0, N1, M1, N2)
        A21 = gsl_matrix_submatrix(A, M1, 0, M2, N1)
        A22 = gsl_matrix_submatrix(A, M1, N1, M2, N2)
        U11 = gsl_matrix_const_submatrix(U, 0, 0, M1, M1)
        U12 = gsl_matrix_const_submatrix(U, 0, M1, M1, M2)
        U22 = gsl_matrix_const_submatrix(U, M1, M1, M2, M2)
        B11 = gsl_matrix_const_submatrix(B, 0, 0, N1, M1)
        B12 = gsl_matrix_const_submatrix(B, 0, M1, N1, M2)
        B21 = gsl_matrix_const_submatrix(B, N1, 0, N2, M1)
        B22 = gsl_matrix_const_submatrix(B, N1, M1, N2, M2)
        status = aux_ApUBT(U11.matrix, B11.matrix, A11.matrix)
        if status:
            return status
        gsl_blas_dgemm(111, 112, 1.0, U12.matrix, B12.matrix, 1.0, A11.matrix)
        status = aux_ApUBT(U11.matrix, B21.matrix, A12.matrix)
        if status:
            return status
        gsl_blas_dgemm(111, 112, 1.0, U12.matrix, B22.matrix, 1.0, A12.matrix)
        status = aux_ApUBT(U22.matrix, B12.matrix, A21.matrix)
        if status:
            return status
        status = aux_ApUBT(U22.matrix, B22.matrix, A22.matrix)
        if status:
            return status
        return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dgemm, gsl_blas_dgemv, gsl_blas_dtrmm, gsl_blas_dtrmv, gsl_blas_dtrsm, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.householder import gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_column, gsl_matrix_const_subrow, gsl_matrix_diagonal, gsl_matrix_row, gsl_matrix_subcolumn
from ..matrix.matrix import gsl_matrix_const_ptr, gsl_matrix_get, gsl_matrix_ptr
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.copy import gsl_matrix_memcpy, gsl_matrix_tricpy
from ..matrix.oper import gsl_matrix_sub
from ..matrix.swap import gsl_matrix_transpose_memcpy
from ..vector.oper import gsl_vector_add_constant, gsl_vector_sub
from ..vector.vector import gsl_vector_get, gsl_vector_ptr
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
