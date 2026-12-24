"""Translated from linalg/cod.c of the GNU Scientific Library 2.9.
Copyright (C) 2016, 2017 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_linalg_COD_decomp_e(A, tau_Q, tau_Z, p, tol, rank, work):
    M = A.size1
    N = A.size2
    if tau_Q.size != (M if M < N else N):
        gsl_error('size of tau_Q must be MIN(M,N)', 19)
        return 19
    elif tau_Z.size != (M if M < N else N):
        gsl_error('size of tau_Z must be MIN(M,N)', 19)
        return 19
    elif p.size != N:
        gsl_error('permutation size must be N', 19)
        return 19
    elif work.size != N:
        gsl_error('work size must be N', 19)
        return 19
    else:
        signum = [0]
        status = gsl_linalg_QRPT_decomp(A, tau_Q, p, (signum, 0), work)
        if status:
            return status
        r = gsl_linalg_QRPT_rank(A, tol)
        if r < N:
            R_upper = gsl_matrix_submatrix(A, 0, 0, r, N)
            t = gsl_vector_subvector(tau_Z, 0, r)
            cod_RZ(R_upper.matrix, t.vector)
        rank[0][rank[1]] = r
        return 0

def gsl_linalg_COD_decomp(A, tau_Q, tau_Z, p, rank, work):
    return gsl_linalg_COD_decomp_e(A, tau_Q, tau_Z, p, -1.0, rank, work)

def gsl_linalg_COD_lssolve(QRZT, tau_Q, tau_Z, perm, rank, b, x, residual):
    M = QRZT.size1
    N = QRZT.size2
    if M < N:
        gsl_error('QRZT matrix must have M>=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif rank > (M if M < N else N):
        gsl_error('rank must be <= MIN(M,N)', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    else:
        R11 = gsl_matrix_const_submatrix(QRZT, 0, 0, rank, rank)
        QTb1 = gsl_vector_subvector(residual, 0, rank)
        x1 = gsl_vector_subvector(x, 0, rank)
        gsl_vector_set_zero(x)
        gsl_vector_memcpy(residual, b)
        gsl_linalg_QR_QTvec(QRZT, tau_Q, residual)
        gsl_vector_memcpy(x1.vector, QTb1.vector)
        gsl_blas_dtrsv(121, 111, 131, R11.matrix, x1.vector)
        cod_householder_Zvec(QRZT, tau_Z, rank, x)
        gsl_permute_vector_inverse(perm, x)
        gsl_vector_set_zero(QTb1.vector)
        gsl_linalg_QR_Qvec(QRZT, tau_Q, residual)
        return 0

def gsl_linalg_COD_lssolve2(lambda_, QRZT, tau_Q, tau_Z, perm, rank, b, x, residual, S, work):
    M = QRZT.size1
    N = QRZT.size2
    if M < N:
        gsl_error('QRZT matrix must have M>=N', 19)
        return 19
    elif M != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif rank > (M if M < N else N):
        gsl_error('rank must be <= MIN(M,N)', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif M != residual.size:
        gsl_error('matrix size must match residual size', 19)
        return 19
    elif S.size1 != rank or S.size2 != rank:
        gsl_error('S must be rank-by-rank', 19)
        return 19
    elif work.size != rank:
        gsl_error('work must be length rank', 19)
        return 19
    else:
        R11 = gsl_matrix_const_submatrix(QRZT, 0, 0, rank, rank)
        c1 = gsl_vector_subvector(residual, 0, rank)
        y1 = gsl_vector_subvector(x, 0, rank)
        gsl_vector_set_zero(x)
        gsl_vector_memcpy(residual, b)
        gsl_linalg_QR_QTvec(QRZT, tau_Q, residual)
        cod_trireg_solve(R11.matrix, lambda_, c1.vector, S, y1.vector, work)
        gsl_vector_memcpy(work, y1.vector)
        cod_householder_Zvec(QRZT, tau_Z, rank, x)
        gsl_permute_vector_inverse(perm, x)
        gsl_blas_dtrmv(121, 111, 131, R11.matrix, work)
        gsl_vector_sub(c1.vector, work)
        gsl_linalg_QR_Qvec(QRZT, tau_Q, residual)
        return 0

def gsl_linalg_COD_unpack(QRZT, tau_Q, tau_Z, rank, Q, R, Z):
    M = QRZT.size1
    N = QRZT.size2
    if tau_Q.size != (M if M < N else N):
        gsl_error('size of tau_Q must be MIN(M,N)', 19)
        return 19
    elif tau_Z.size != (M if M < N else N):
        gsl_error('size of tau_Z must be MIN(M,N)', 19)
        return 19
    elif rank > (M if M < N else N):
        gsl_error('rank must be <= MIN(M,N)', 19)
        return 19
    elif Q.size1 != M or Q.size2 != M:
        gsl_error('Q must by M-by-M', 19)
        return 19
    elif R.size1 != M or R.size2 != N:
        gsl_error('R must by M-by-N', 19)
        return 19
    elif Z.size1 != N or Z.size2 != N:
        gsl_error('Z must by N-by-N', 19)
        return 19
    else:
        R11 = gsl_matrix_submatrix(R, 0, 0, rank, rank)
        QRZT11 = gsl_matrix_const_submatrix(QRZT, 0, 0, rank, rank)
        gsl_matrix_set_identity(Q)
        for i in range((M if M < N else N) - 1, -1, -1):
            h = gsl_matrix_const_subcolumn(QRZT, i, i, M - i & 18446744073709551615)
            m = gsl_matrix_submatrix(Q, i, i, M - i & 18446744073709551615, M - i & 18446744073709551615)
            work = gsl_matrix_subcolumn(R, 0, 0, M - i & 18446744073709551615)
            ti = tau_Q.data[0][tau_Q.data[1] + i * tau_Q.stride]
            ptr = gsl_vector_ptr(h.vector, 0)
            tmp = ptr[0][ptr[1]]
            ptr[0][ptr[1]] = 1.0
            gsl_linalg_householder_left(ti, h.vector, m.matrix, work.vector)
            ptr[0][ptr[1]] = tmp
        gsl_matrix_set_identity(Z)
        if rank < N:
            work = gsl_matrix_row(R, 0)
            gsl_linalg_COD_matZ(QRZT, tau_Z, rank, Z, work.vector)
        gsl_matrix_set_zero(R)
        gsl_matrix_tricpy(121, 131, R11.matrix, QRZT11.matrix)
        return 0

def gsl_linalg_COD_matZ(QRZT, tau_Z, rank, A, work):
    M = A.size1
    N = A.size2
    if tau_Z.size != (QRZT.size1 if QRZT.size1 < QRZT.size2 else QRZT.size2):
        gsl_error('tau_Z must be GSL_MIN(M,N)', 19)
        return 19
    elif QRZT.size2 != N:
        gsl_error('QRZT must have N columns', 19)
        return 19
    elif work.size != M:
        gsl_error('workspace must be length M', 19)
        return 19
    else:
        if rank < N:
            for i in range(rank - 1, -1, -1):
                h = gsl_matrix_const_subrow(QRZT, i, rank, N - rank & 18446744073709551615)
                m = gsl_matrix_submatrix(A, 0, i, M, N - i & 18446744073709551615)
                ti = tau_Z.data[0][tau_Z.data[1] + i * tau_Z.stride]
                cod_householder_mh(ti, h.vector, m.matrix, work)
        return 0

def cod_RZ(A, tau):
    M = A.size1
    N = A.size2
    if tau.size != M:
        gsl_error('tau has wrong size', 19)
        return 19
    elif N < M:
        gsl_error('N must be >= M', 4)
        return 4
    elif M == N:
        gsl_vector_set_all(tau, 0.0)
        return 0
    else:
        for k in range(M - 1, -1, -1):
            alpha = gsl_matrix_ptr(A, k, k)
            z = gsl_matrix_subrow(A, k, M, N - M & 18446744073709551615)
            tauk = cod_householder_transform(alpha, z.vector)
            gsl_vector_set(tau, k, tauk)
            if tauk != 0.0 and k > 0:
                w = gsl_vector_subvector(tau, 0, k)
                B = gsl_matrix_submatrix(A, 0, k, k, N - k & 18446744073709551615)
                cod_householder_mh(tauk, z.vector, B.matrix, w.vector)
        return 0

def cod_householder_transform(alpha, v):
    xnorm = gsl_blas_dnrm2(v)
    if xnorm == 0.0:
        return 0.0
    beta = -(1.0 if alpha[0][alpha[1]] >= 0.0 else -1.0) * gsl_hypot(alpha[0][alpha[1]], xnorm)
    tau = (beta - alpha[0][alpha[1]]) / beta if beta else _fdiv(beta - alpha[0][alpha[1]], beta)
    s = alpha[0][alpha[1]] - beta
    if abs(s) > 2.2250738585072014e-308:
        gsl_blas_dscal(1.0 / s if s else _fdiv(1.0, s), v)
    else:
        gsl_blas_dscal(2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s), v)
        gsl_blas_dscal(4503599627370496.0, v)
    alpha[0][alpha[1]] = beta
    return tau

def cod_householder_hv(tau, v, w):
    if tau == 0.0:
        return 0
    else:
        M = w.size
        L = v.size
        w0 = w.data[0][w.data[1] + 0 * w.stride]
        w1 = gsl_vector_subvector(w, M - L & 18446744073709551615, L)
        d1 = [0.0]
        gsl_blas_ddot(v, w1.vector, (d1, 0))
        d = w0 + d1[0]
        gsl_vector_set(w, 0, w0 - tau * d)
        gsl_blas_daxpy(-tau * d, v, w1.vector)
        return 0

def cod_householder_mh(tau, v, A, work):
    if tau == 0.0:
        return 0
    else:
        M = A.size1
        N = A.size2
        L = v.size
        A1 = gsl_matrix_subcolumn(A, 0, 0, M)
        C = gsl_matrix_submatrix(A, 0, N - L & 18446744073709551615, M, L)
        gsl_vector_memcpy(work, A1.vector)
        gsl_blas_dgemv(111, 1.0, C.matrix, v, 1.0, work)
        gsl_blas_daxpy(-tau, work, A1.vector)
        gsl_blas_dger(-tau, work, v, C.matrix)
        return 0

def cod_householder_Zvec(QRZT, tau_Z, rank, v):
    M = QRZT.size1
    N = QRZT.size2
    if tau_Z.size != (M if M < N else N):
        gsl_error('tau_Z must be GSL_MIN(M,N)', 19)
        return 19
    elif v.size != N:
        gsl_error('v must be length N', 19)
        return 19
    else:
        if rank < N:
            for i in range(rank):
                h = gsl_matrix_const_subrow(QRZT, i, rank, N - rank & 18446744073709551615)
                w = gsl_vector_subvector(v, i, N - i & 18446744073709551615)
                ti = tau_Z.data[0][tau_Z.data[1] + i * tau_Z.stride]
                cod_householder_hv(ti, h.vector, w.vector)
        return 0

def cod_trireg_solve(R, lambda_, b, S, x, work):
    N = R.size2
    diag = gsl_matrix_const_diagonal(R)
    if lambda_ <= 0.0:
        gsl_error('lambda must be positive', 4)
        return 4
    gsl_matrix_transpose_tricpy(121, 132, S, R)
    gsl_vector_memcpy(work, diag.vector)
    gsl_vector_memcpy(x, b)
    for j in range(N):
        bj = 0.0
        gsl_matrix_set(S, j, j, lambda_)
        for k in range(j + 1, N):
            gsl_matrix_set(S, k, k, 0.0)
        for k in range(j, N):
            xk = x.data[0][x.data[1] + k * x.stride]
            rkk = work.data[0][work.data[1] + k * work.stride]
            skk = S.data[0][S.data[1] + k * S.tda + k]
            if skk == 0.0:
                continue
            if abs(rkk) < abs(skk):
                cotangent = rkk / skk if skk else _fdiv(rkk, skk)
                sine = _fdiv(0.5, _sqrt(0.25 + 0.25 * cotangent * cotangent))
                cosine = sine * cotangent
            else:
                tangent = skk / rkk if rkk else _fdiv(skk, rkk)
                cosine = _fdiv(0.5, _sqrt(0.25 + 0.25 * tangent * tangent))
                sine = cosine * tangent
            new_rkk = cosine * rkk + sine * skk
            new_xk = cosine * xk + sine * bj
            bj = -sine * xk + cosine * bj
            gsl_vector_set(work, k, new_rkk)
            gsl_matrix_set(S, k, k, new_rkk)
            gsl_vector_set(x, k, new_xk)
            for i in range(k + 1, N):
                sik = S.data[0][S.data[1] + i * S.tda + k]
                sii = S.data[0][S.data[1] + i * S.tda + i]
                new_sik = cosine * sik + sine * sii
                new_sii = -sine * sik + cosine * sii
                gsl_matrix_set(S, i, k, new_sik)
                gsl_matrix_set(S, i, i, new_sii)
    gsl_blas_dtrsv(122, 112, 131, S, x)
    return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dger, gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.qrpt import gsl_linalg_QRPT_decomp, gsl_linalg_QRPT_rank
from ..linalg.qr import gsl_linalg_QR_QTvec, gsl_linalg_QR_Qvec
from ..linalg.householder import gsl_linalg_householder_left
from ..matrix.rowcol import gsl_matrix_const_diagonal, gsl_matrix_const_subcolumn, gsl_matrix_const_subrow, gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_identity, gsl_matrix_set_zero
from ..matrix.swap import gsl_matrix_transpose_tricpy
from ..matrix.copy import gsl_matrix_tricpy
from ..permutation.permute import gsl_permute_vector_inverse
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all, gsl_vector_set_zero
from ..vector.oper import gsl_vector_sub
from ..vector.subvector import gsl_vector_subvector
