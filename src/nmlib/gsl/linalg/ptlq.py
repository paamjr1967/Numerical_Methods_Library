"""Translated from linalg/ptlq.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Copyright (C) 2004 Joerg Wensch, modifications for LQ.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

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

def gsl_linalg_PTLQ_decomp(A, tau, p, signum, norm):
    N = A.size1
    M = A.size2
    if tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif p.size != N:
        gsl_error('permutation size must be N', 19)
        return 19
    elif norm.size != N:
        gsl_error('norm size must be N', 19)
        return 19
    else:
        signum[0][signum[1]] = 1
        gsl_permutation_init(p)
        for i in range(N):
            c = gsl_matrix_row(A, i)
            x = gsl_blas_dnrm2(c.vector)
            gsl_vector_set(norm, i, x)
        for i in range(M if M < N else N):
            max_norm = norm.data[0][norm.data[1] + i * norm.stride]
            kmax = i
            for j in range(i + 1, N):
                x = norm.data[0][norm.data[1] + j * norm.stride]
                if x > max_norm:
                    max_norm = x
                    kmax = j
            if kmax != i:
                gsl_matrix_swap_rows(A, i, kmax)
                gsl_permutation_swap(p, i, kmax)
                gsl_vector_swap_elements(norm, i, kmax)
                signum[0][signum[1]] = -signum[0][signum[1]]
            c = gsl_matrix_subrow(A, i, i, M - i & 18446744073709551615)
            tau_i = gsl_linalg_householder_transform(c.vector)
            gsl_vector_set(tau, i, tau_i)
            if i + 1 < N:
                m = gsl_matrix_submatrix(A, i + 1, i, N - (i + 1) & 18446744073709551615, M - i & 18446744073709551615)
                gsl_linalg_householder_mh(tau_i, c.vector, m.matrix)
            if i + 1 < M:
                for j in range(i + 1, N):
                    x = norm.data[0][norm.data[1] + j * norm.stride]
                    if x > 0.0:
                        y = 0.0
                        temp = A.data[0][A.data[1] + j * A.tda + i] / x if x else _fdiv(A.data[0][A.data[1] + j * A.tda + i], x)
                        if abs(temp) >= 1.0:
                            y = 0.0
                        else:
                            y = x * _sqrt(1.0 - temp * temp)
                        if abs(y / x if x else _fdiv(y, x)) < _sqrt(20.0) * 1.4901161193847656e-08:
                            c = gsl_matrix_subrow(A, j, i + 1, M - (i + 1) & 18446744073709551615)
                            y = gsl_blas_dnrm2(c.vector)
                        gsl_vector_set(norm, j, y)
        return 0

def gsl_linalg_PTLQ_decomp2(A, q, r, tau, p, signum, norm):
    N = A.size1
    M = A.size2
    if q.size1 != M or q.size2 != M:
        gsl_error('q must be M x M', 19)
        return 19
    elif r.size1 != N or r.size2 != M:
        gsl_error('r must be N x M', 19)
        return 19
    elif tau.size != (M if M < N else N):
        gsl_error('size of tau must be MIN(M,N)', 19)
        return 19
    elif p.size != N:
        gsl_error('permutation size must be N', 19)
        return 19
    elif norm.size != N:
        gsl_error('norm size must be N', 19)
        return 19
    gsl_matrix_memcpy(r, A)
    gsl_linalg_PTLQ_decomp(r, tau, p, signum, norm)
    gsl_linalg_LQ_unpack(r, tau, q, r)
    return 0

def gsl_linalg_PTLQ_solve_T(QR, tau, p, b, x):
    if QR.size1 != QR.size2:
        gsl_error('QR matrix must be square', 20)
        return 20
    elif QR.size2 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif QR.size2 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif QR.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_linalg_PTLQ_svx_T(QR, tau, p, x)
        return 0

def gsl_linalg_PTLQ_svx_T(LQ, tau, p, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size2 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif LQ.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_linalg_LQ_vecQT(LQ, tau, x)
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_PTLQ_LQsolve_T(Q, L, p, b, x):
    if Q.size1 != Q.size2 or L.size1 != L.size2:
        return 20
    elif (Q.size1 != p.size or Q.size1 != L.size1) or Q.size1 != b.size:
        return 19
    else:
        gsl_blas_dgemv(111, 1.0, Q, b, 0.0, x)
        gsl_blas_dtrsv(122, 112, 131, L, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_PTLQ_Lsolve_T(LQ, p, b, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LQ.size2 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    elif p.size != x.size:
        gsl_error('permutation size must match x size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_PTLQ_Lsvx_T(LQ, p, x):
    if LQ.size1 != LQ.size2:
        gsl_error('LQ matrix must be square', 20)
        return 20
    elif LQ.size2 != x.size:
        gsl_error('matrix size must match x size', 19)
        return 19
    elif p.size != x.size:
        gsl_error('permutation size must match x size', 19)
        return 19
    else:
        gsl_blas_dtrsv(122, 112, 131, LQ, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_PTLQ_update(Q, L, p, v, w):
    if Q.size1 != Q.size2 or L.size1 != L.size2:
        return 20
    elif (L.size1 != Q.size2 or v.size != Q.size2) or w.size != Q.size2:
        return 19
    else:
        N = Q.size1
        M = Q.size2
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
            p_j = p.data[0][p.data[1] + j]
            vj = v.data[0][v.data[1] + p_j * v.stride]
            gsl_matrix_set(L, j, 0, lj0 + w0 * vj)
        for k in range(1, N):
            c = [0.0]
            s = [0.0]
            diag = L.data[0][L.data[1] + (k - 1 & 18446744073709551615) * L.tda + (k - 1 & 18446744073709551615)]
            offdiag = L.data[0][L.data[1] + (k - 1 & 18446744073709551615) * L.tda + k]
            gsl_linalg_givens(diag, offdiag, (c, 0), (s, 0))
            apply_givens_lq(M, N, Q, L, k - 1 & 18446744073709551615, k, c[0], s[0])
        return 0
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.lq import gsl_linalg_LQ_unpack, gsl_linalg_LQ_vecQT
from ..linalg.inline import gsl_linalg_givens, gsl_linalg_givens_gv
from ..linalg.householder import gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.rowcol import gsl_matrix_row, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.swap import gsl_matrix_swap_rows
from ..permutation.inline import gsl_permutation_get
from ..permutation.init import gsl_permutation_init
from ..permutation.permutation import gsl_permutation_swap
from ..permutation.permute import gsl_permute_vector_inverse
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.swap import gsl_vector_swap_elements
