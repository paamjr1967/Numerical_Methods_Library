"""Translated from linalg/lq.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Copyright (C) 2004 Joerg Wensch, modifications for LQ.
GNU General Public License, version 3 or later.
"""

def apply_givens_qr(M, N, Q, R, i, j, c, s):
    for k in range(M):
        qki = Q.data[0][Q.data[1] + k * Q.tda + i]
        qkj = Q.data[0][Q.data[1] + k * Q.tda + j]
        gsl_matrix_set(Q, k, i, qki * c - qkj * s)
        gsl_matrix_set(Q, k, j, qki * s + qkj * c)
    for k in range(i if i < j else j, N):
        rik = R.data[0][R.data[1] + i * R.tda + k]
        rjk = R.data[0][R.data[1] + j * R.tda + k]
        gsl_matrix_set(R, i, k, c * rik - s * rjk)
        gsl_matrix_set(R, j, k, s * rik + c * rjk)

def apply_givens_lq(M, N, Q, L, i, j, c, s):
    for k in range(M):
        qik = Q.data[0][Q.data[1] + i * Q.tda + k]
        qjk = Q.data[0][Q.data[1] + j * Q.tda + k]
        gsl_matrix_set(Q, i, k, qik * c - qjk * s)
        gsl_matrix_set(Q, j, k, qik * s + qjk * c)
    for k in range(i if i < j else j, N):
        lki = L.data[0][L.data[1] + k * L.tda + i]
        lkj = L.data[0][L.data[1] + k * L.tda + j]
        gsl_matrix_set(L, k, i, c * lki - s * lkj)
        gsl_matrix_set(L, k, j, s * lki + c * lkj)

def gsl_linalg_LQ_decomp(A, tau):
    N = A.size1
    M = A.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_subrow(A, i, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(c.vector)
            gsl_vector_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_submatrix(A, i + 1, i, N - (i + 1) & 18446744073709551615, M - i & 18446744073709551615)
                gsl_linalg_householder_mh(tau_i, c.vector, m.matrix)
        return 0

def gsl_linalg_LQ_solve_T(LQ, tau, b, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size2 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LQ.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_linalg_LQ_svx_T(LQ, tau, x)
        return 0

def gsl_linalg_LQ_svx_T(LQ, tau, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size1 != x.size:
        gsl_error('matrix size must match x/rhs size', 19)
        return 19
    else:
        gsl_linalg_LQ_vecQT(LQ, tau, x)
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        return 0

def gsl_linalg_LQ_lssolve_T(LQ, tau, b, x, residual):
    N = LQ.size1
    M = LQ.size2
    if M < N:
        gsl_error('LQ matrix must have M>=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    else:
        L = gsl_matrix_const_submatrix(LQ, 0, 0, N, N)
        c = gsl_vector_subvector(residual, 0, N)
        gsl_vector_memcpy(residual, b)
        gsl_linalg_LQ_vecQT(LQ, tau, residual)
        gsl_vector_memcpy(x, c.vector)
        gsl_blas_dtrsv(122, 112, 131, L.matrix, x)
        gsl_vector_set_zero(c.vector)
        gsl_linalg_LQ_vecQ(LQ, tau, residual)
        return 0

def gsl_linalg_LQ_Lsolve_T(LQ, b, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LQ.size1 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        return 0

def gsl_linalg_LQ_Lsvx_T(LQ, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size2 != x.size:
        gsl_error('matrix size must match rhs size', 19)
        return 19
    else:
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        return 0

def gsl_linalg_L_solve_T(L, b, x):
    if L.size1 != L.size2:
        gsl_error('R matrix must be square', 20)
        return 20
    elif L.size2 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif L.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(122, 112, 131, L, x)
        return 0

def gsl_linalg_LQ_vecQT(LQ, tau, v):
    N = LQ.size1
    M = LQ.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif v.size != M:
        gsl_error('vector size must be M', 19)
        return 19
    else:
        for i in range(M if M < N else N):
            c = gsl_matrix_const_row(LQ, i)
            h = gsl_vector_const_subvector(c.vector, i, M - i & 18446744073709551615)
            w = gsl_vector_subvector(v, i, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hv(ti, h.vector, w.vector)
        return 0

def gsl_linalg_LQ_vecQ(LQ, tau, v):
    N = LQ.size1
    M = LQ.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif v.size != M:
        gsl_error('vector size must be M', 19)
        return 19
    else:
        for i in range((M if M < N else N) - 1, -1, -1):
            c = gsl_matrix_const_row(LQ, i)
            h = gsl_vector_const_subvector(c.vector, i, M - i & 18446744073709551615)
            w = gsl_vector_subvector(v, i, M - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hv(ti, h.vector, w.vector)
        return 0

def gsl_linalg_LQ_unpack(LQ, tau, Q, L):
    M = LQ.size1
    N = LQ.size2
    if Q.size1 != N or Q.size2 != N:
        gsl_error('Q matrix must be N x N', 20)
        return 20
    elif L.size1 != M or L.size2 != N:
        gsl_error('L matrix must be N x M', 19)
        return 19
    elif tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    else:
        gsl_matrix_set_identity(Q)
        for i in range((M if M < N else N) - 1, -1, -1):
            h = gsl_matrix_const_subrow(LQ, i, i, N - i & 18446744073709551615)
            m = gsl_matrix_submatrix(Q, i, i, N - i & 18446744073709551615, N - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_mh(ti, h.vector, m.matrix)
        for i in range(M):
            l_border = i if i < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615
            for j in range(l_border + 1):
                gsl_matrix_set(L, i, j, LQ.data[0][LQ.data[1] + i * LQ.tda + j])
            for j in range(l_border + 1, N):
                gsl_matrix_set(L, i, j, 0.0)
        return 0

def gsl_linalg_LQ_update(Q, L, v, w):
    N = L.size1
    M = L.size2
    if Q.size1 != M or Q.size2 != M:
        gsl_error('Q matrix must be N x N if L is M x N', 20)
        return 20
    elif w.size != M:
        gsl_error('w must be length N if L is M x N', 19)
        return 19
    elif v.size != N:
        gsl_error('v must be length M if L is M x N', 19)
        return 19
    else:
        for k in range(M - 1 & 18446744073709551615, 0, -1):
            c = [0.0]
            s = [0.0]
            wk = w.data[0][w.data[1] + k * w.stride]
            wkm1 = w.data[0][w.data[1] + (k - 1 & 18446744073709551615) * w.stride]
            gsl_linalg_givens(wkm1, wk, (c, 0), (s, 0))
            gsl_linalg_givens_gv(w, k - 1 & 18446744073709551615, k, c[0], s[0])
            apply_givens_lq(M, N, Q, L, k - 1 & 18446744073709551615, k, c[0], s[0])
        w0 = w.data[0][w.data[1] + 0 * w.stride]
        for j in range(N):
            lj0 = L.data[0][L.data[1] + j * L.tda + 0]
            vj = v.data[0][v.data[1] + j * v.stride]
            gsl_matrix_set(L, j, 0, lj0 + w0 * vj)
        for k in range(1, M if M < N + 1 else N + 1):
            c = [0.0]
            s = [0.0]
            diag = L.data[0][L.data[1] + (k - 1 & 18446744073709551615) * L.tda + (k - 1 & 18446744073709551615)]
            offdiag = L.data[0][L.data[1] + (k - 1 & 18446744073709551615) * L.tda + k]
            gsl_linalg_givens(diag, offdiag, (c, 0), (s, 0))
            apply_givens_lq(M, N, Q, L, k - 1 & 18446744073709551615, k, c[0], s[0])
            gsl_matrix_set(L, k - 1 & 18446744073709551615, k, 0.0)
        return 0

def gsl_linalg_LQ_LQsolve(Q, L, b, x):
    N = L.size1
    M = L.size2
    if M != N:
        return 20
    elif (Q.size1 != M or b.size != M) or x.size != M:
        return 19
    else:
        gsl_blas_dgemv(111, 1.0, Q, b, 0.0, x)
        gsl_blas_dtrsv(122, 112, 131, L, x)
        return 0

def gsl_linalg_LQ_lssolve(LQ, tau, b, x, residual):
    M = LQ.size1
    N = LQ.size2
    if M > N:
        gsl_error('LQ matrix must have M<=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    else:
        L1 = gsl_matrix_const_submatrix(LQ, 0, 0, M, M)
        x1 = gsl_vector_subvector(x, 0, M)
        gsl_vector_memcpy(x1.vector, b)
        for i in range(M, N):
            gsl_vector_set(x, i, 0.0)
        gsl_blas_dtrsv(122, 111, 131, L1.matrix, x1.vector)
        gsl_vector_memcpy(residual, x1.vector)
        gsl_blas_dtrmv(122, 111, 131, L1.matrix, residual)
        gsl_vector_sub(residual, b)
        gsl_vector_scale(residual, -1.0)
        gsl_linalg_LQ_QTvec(LQ, tau, x)
        return 0

def gsl_linalg_LQ_QTvec(LQ, tau, v):
    M = LQ.size1
    N = LQ.size2
    v_size = v.size
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif v_size < (M if M < N else N):
        gsl_error('vector size must be at least MIN(M,N)', 19)
        return 19
    else:
        for i in range((M if M < N else N) - 1, -1, -1):
            h = gsl_matrix_const_subrow(LQ, i, i, v_size - i & 18446744073709551615)
            w = gsl_vector_subvector(v, i, v_size - i & 18446744073709551615)
            ti = tau.data[0][tau.data[1] + i * tau.stride]
            gsl_linalg_householder_hv(ti, h.vector, w.vector)
        return 0
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.inline import gsl_linalg_givens, gsl_linalg_givens_gv
from ..linalg.householder import gsl_linalg_householder_hv, gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_const_row, gsl_matrix_const_subrow, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_identity
from ..vector.subvector import gsl_vector_const_subvector, gsl_vector_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_scale, gsl_vector_sub
from ..vector.init import gsl_vector_set_zero
