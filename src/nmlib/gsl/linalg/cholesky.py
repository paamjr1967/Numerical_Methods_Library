"""Translated from linalg/cholesky.c of the GNU Scientific Library 2.9.
Copyright (C) 2000 Thomas Walter
Copyright (C) 2000, 2001, 2002, 2003, 2005, 2007 Brian Gough, Gerard Jungman
Copyright (C) 2016, 2019 Patrick Alken
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _ps, _sqrt
from .._types import gsl_matrix

def gsl_linalg_cholesky_decomp(A):
    status = gsl_linalg_cholesky_decomp1(A)
    if status == 0:
        gsl_matrix_transpose_tricpy(122, 132, A, A)
    return status

def gsl_linalg_cholesky_decomp1(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    else:
        gsl_matrix_transpose_tricpy(122, 132, A, A)
        return cholesky_decomp_L3(A)

def gsl_linalg_cholesky_solve(LLT, b, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_cholesky_svx(LLT, x)
        return status

def gsl_linalg_cholesky_svx(LLT, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_blas_dtrsv(122, 111, 131, LLT, x)
        gsl_blas_dtrsv(122, 112, 131, LLT, x)
        return 0

def gsl_linalg_cholesky_solve_mat(LLT, B, X):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size1 != B.size1:
        gsl_error('matrix size must match B size', 19)
        return 19
    elif LLT.size2 != X.size1:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_matrix_memcpy(X, B)
        status = gsl_linalg_cholesky_svx_mat(LLT, X)
        return status

def gsl_linalg_cholesky_svx_mat(LLT, X):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size2 != X.size1:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_blas_dtrsm(141, 122, 111, 131, 1.0, LLT, X)
        gsl_blas_dtrsm(141, 122, 112, 131, 1.0, LLT, X)
        return 0

def gsl_linalg_cholesky_invert(LLT):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    else:
        status = gsl_linalg_tri_invert(122, 131, LLT)
        if status:
            return status
        status = gsl_linalg_tri_LTL(LLT)
        if status:
            return status
        gsl_matrix_transpose_tricpy(122, 132, LLT, LLT)
        return 0

def gsl_linalg_cholesky_decomp_unit(A, D):
    N = A.size1
    stat_chol = gsl_linalg_cholesky_decomp1(A)
    if stat_chol == 0:
        for i in range(N):
            C_ii = A.data[0][A.data[1] + i * A.tda + i]
            gsl_vector_set(D, i, C_ii * C_ii)
        for i in range(N):
            for j in range(N):
                gsl_matrix_set(A, i, j, _fdiv(A.data[0][A.data[1] + i * A.tda + j], _sqrt(D.data[0][D.data[1] + j * D.stride])))
        for i in range(N):
            for j in range(i + 1, N):
                gsl_matrix_set(A, i, j, A.data[0][A.data[1] + j * A.tda + i])
    return stat_chol

def gsl_linalg_cholesky_scale(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('A is not a square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for i in range(N):
            Aii = A.data[0][A.data[1] + i * A.tda + i]
            if Aii <= 0.0:
                gsl_vector_set(S, i, 1.0)
            else:
                gsl_vector_set(S, i, _fdiv(1.0, _sqrt(Aii)))
        return 0

def gsl_linalg_cholesky_scale_apply(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('A is not a square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for j in range(N):
            sj = S.data[0][S.data[1] + j * S.stride]
            for i in range(j, N):
                si = S.data[0][S.data[1] + i * S.stride]
                Aij = gsl_matrix_ptr(A, i, j)
                Aij[0][Aij[1]] *= si * sj
        return 0

def gsl_linalg_cholesky_decomp2(A, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('cholesky decomposition requires square matrix', 20)
        return 20
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        status = gsl_linalg_cholesky_scale(A, S)
        if status:
            return status
        status = gsl_linalg_cholesky_scale_apply(A, S)
        if status:
            return status
        status = gsl_linalg_cholesky_decomp1(A)
        if status:
            return status
        return 0

def gsl_linalg_cholesky_svx2(LLT, S, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size2 != S.size:
        gsl_error('matrix size must match S', 19)
        return 19
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_mul(x, S)
        gsl_blas_dtrsv(122, 111, 131, LLT, x)
        gsl_blas_dtrsv(122, 112, 131, LLT, x)
        gsl_vector_mul(x, S)
        return 0

def gsl_linalg_cholesky_solve2(LLT, S, b, x):
    if LLT.size1 != LLT.size2:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif LLT.size1 != S.size:
        gsl_error('matrix size must match S size', 19)
        return 19
    elif LLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_cholesky_svx2(LLT, S, x)
        return status

def gsl_linalg_cholesky_rcond(LLT, rcond, work):
    M = LLT.size1
    N = LLT.size2
    if M != N:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        Anorm = cholesky_norm1(LLT, work)
        Ainvnorm = [0.0]
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        status = gsl_linalg_invnorm1(N, cholesky_Ainv, LLT, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def cholesky_norm1(LLT, work):
    N = LLT.size1
    max_ = 0.0
    for j in range(N):
        sum = 0.0
        lj = gsl_matrix_const_subrow(LLT, j, 0, j + 1)
        Ajj = [0.0]
        gsl_blas_ddot(lj.vector, lj.vector, (Ajj, 0))
        for i in range(j):
            wi = gsl_vector_ptr(work, i)
            Aij = LLT.data[0][LLT.data[1] + i * LLT.tda + j]
            absAij = abs(Aij)
            sum += absAij
            wi[0][wi[1]] += absAij
        gsl_vector_set(work, j, sum + abs(Ajj[0]))
    for i in range(N):
        wi_1 = work.data[0][work.data[1] + i * work.stride]
        max_ = max_ if max_ > wi_1 else wi_1
    return max_

def cholesky_Ainv(TransA, x, params):
    A = _ps(params, gsl_matrix)
    status = gsl_blas_dtrsv(122, 111, 131, A, x)
    if status:
        return status
    status = gsl_blas_dtrsv(122, 112, 131, A, x)
    if status:
        return status
    return 0

def cholesky_decomp_L2(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    else:
        for j in range(N):
            v = gsl_matrix_subcolumn(A, j, j, N - j & 18446744073709551615)
            if j > 0:
                w = gsl_matrix_subrow(A, j, 0, j)
                m = gsl_matrix_submatrix(A, j, 0, N - j & 18446744073709551615, j)
                gsl_blas_dgemv(111, -1.0, m.matrix, w.vector, 1.0, v.vector)
            ajj = A.data[0][A.data[1] + j * A.tda + j]
            if ajj <= 0.0:
                gsl_error('matrix is not positive definite', 1)
                return 1
            ajj = _sqrt(ajj)
            gsl_vector_scale(v.vector, 1.0 / ajj if ajj else _fdiv(1.0, ajj))
        return 0

def cholesky_decomp_L3(A):
    N = A.size1
    if N != A.size2:
        gsl_error('Cholesky decomposition requires square matrix', 20)
        return 20
    elif N <= 24:
        return cholesky_decomp_L2(A)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A21 = gsl_matrix_submatrix(A, N1, 0, N2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, N2, N2)
        status = cholesky_decomp_L3(A11.matrix)
        if status:
            return status
        gsl_blas_dtrsm(142, 122, 112, 131, 1.0, A11.matrix, A21.matrix)
        gsl_blas_dsyrk(122, 111, -1.0, A21.matrix, 1.0, A22.matrix)
        status = cholesky_decomp_L3(A22.matrix)
        if status:
            return status
        return 0
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dsyrk, gsl_blas_dtrsm, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.condest import gsl_linalg_invnorm1
from ..linalg.trimult import gsl_linalg_tri_LTL
from ..linalg.invtri import gsl_linalg_tri_invert
from ..matrix.rowcol import gsl_matrix_const_subrow, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.swap import gsl_matrix_transpose_tricpy
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul, gsl_vector_scale
