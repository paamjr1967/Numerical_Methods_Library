"""Translated from linalg/cholesky_band.c of the GNU Scientific Library 2.9.
Copyright (C) 2018, 2019, 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _i32, _ps, _sqrt
from .._types import gsl_matrix

def gsl_linalg_cholesky_band_decomp(A):
    N = A.size1
    ndiag = A.size2
    if ndiag > N:
        gsl_error('invalid matrix dimensions', 19)
        return 19
    else:
        p = ndiag - 1 & 18446744073709551615
        kld = 1 if 1 > p else p
        if ndiag > 1:
            Anorm = cholesky_band_norm1(A)
            gsl_matrix_set(A, N - 1 & 18446744073709551615, p, Anorm)
        for j in range(N):
            ajj = A.data[0][A.data[1] + j * A.tda + 0]
            if ajj <= 0.0:
                gsl_error('matrix is not positive definite', 1)
                return 1
            ajj = _sqrt(ajj)
            gsl_matrix_set(A, j, 0, ajj)
            lenv = p if p < N - j - 1 & 18446744073709551615 else N - j - 1 & 18446744073709551615
            if lenv > 0:
                v = gsl_matrix_subrow(A, j, 1, lenv)
                m = gsl_matrix_submatrix(A, j + 1, 0, lenv, lenv)
                gsl_blas_dscal(1.0 / ajj if ajj else _fdiv(1.0, ajj), v.vector)
                m.matrix.tda = kld & 18446744073709551615
                gsl_blas_dsyr(121, -1.0, v.vector, m.matrix)
        return 0

def gsl_linalg_cholesky_band_solve(LLT, b, x):
    if LLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LLT.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_cholesky_band_svx(LLT, x)
        return status

def gsl_linalg_cholesky_band_svx(LLT, x):
    if LLT.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        cblas_dtbsv(102, 122, 111, 131, LLT.size1, _i32(LLT.size2 - 1), LLT.data, LLT.tda, x.data, x.stride)
        cblas_dtbsv(102, 122, 112, 131, LLT.size1, _i32(LLT.size2 - 1), LLT.data, LLT.tda, x.data, x.stride)
        return 0

def gsl_linalg_cholesky_band_solvem(LLT, B, X):
    if LLT.size1 != B.size1:
        gsl_error('LLT size1 must match B size1', 19)
        return 19
    elif LLT.size1 != X.size1:
        gsl_error('LLT size1 must match solution size1', 19)
        return 19
    elif B.size2 != X.size2:
        gsl_error('B size2 must match X size2', 19)
        return 19
    else:
        gsl_matrix_memcpy(X, B)
        status = gsl_linalg_cholesky_band_svxm(LLT, X)
        return status

def gsl_linalg_cholesky_band_svxm(LLT, X):
    if LLT.size1 != X.size1:
        gsl_error('LLT size1 must match solution size1', 19)
        return 19
    else:
        nrhs = X.size2
        for j in range(nrhs):
            xj = gsl_matrix_column(X, j)
            status = gsl_linalg_cholesky_band_svx(LLT, xj.vector)
            if status:
                return status
        return 0

def gsl_linalg_cholesky_band_invert(LLT, Ainv):
    if Ainv.size1 != Ainv.size2:
        gsl_error('Ainv must be square', 20)
        return 20
    elif LLT.size1 != Ainv.size1:
        gsl_error('cholesky matrix has different dimensions from Ainv', 19)
        return 19
    else:
        status = gsl_linalg_cholesky_band_unpack(LLT, Ainv)
        if status:
            return status
        status = gsl_linalg_cholesky_invert(Ainv)
        if status:
            return status
        return 0

def gsl_linalg_cholesky_band_unpack(LLT, L):
    N = LLT.size1
    if N != L.size1:
        gsl_error('L matrix does not match LLT dimensions', 19)
        return 19
    elif L.size1 != L.size2:
        gsl_error('L matrix is not square', 20)
        return 20
    else:
        p = LLT.size2 - 1 & 18446744073709551615
        for i in range(p + 1):
            v = gsl_matrix_const_subcolumn(LLT, i, 0, N - i & 18446744073709551615)
            w = gsl_matrix_subdiagonal(L, i)
            gsl_vector_memcpy(w.vector, v.vector)
        for i in range(p + 1, N):
            w = gsl_matrix_subdiagonal(L, i)
            gsl_vector_set_zero(w.vector)
        return 0

def gsl_linalg_cholesky_band_rcond(LLT, rcond, work):
    N = LLT.size1
    if work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        ndiag = LLT.size2
        Ainvnorm = [0.0]
        if ndiag == 1:
            v = gsl_matrix_const_column(LLT, 0)
            Anorm = gsl_vector_max(v.vector)
            Anorm = Anorm * Anorm
        else:
            Anorm = LLT.data[0][LLT.data[1] + (N - 1 & 18446744073709551615) * LLT.tda + (ndiag - 1 & 18446744073709551615)]
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        status = gsl_linalg_invnorm1(N, cholesky_band_Ainv, LLT, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def gsl_linalg_cholesky_band_scale(A, S):
    N = A.size1
    ndiag = A.size2
    if ndiag > N:
        gsl_error('invalid matrix dimensions', 19)
        return 19
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for i in range(N):
            Aii = A.data[0][A.data[1] + i * A.tda + 0]
            if Aii <= 0.0:
                gsl_vector_set(S, i, 1.0)
            else:
                gsl_vector_set(S, i, _fdiv(1.0, _sqrt(Aii)))
        return 0

def gsl_linalg_cholesky_band_scale_apply(A, S):
    N = A.size1
    ndiag = A.size2
    if ndiag > N:
        gsl_error('invalid matrix dimensions', 19)
        return 19
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        for j in range(N):
            sj = S.data[0][S.data[1] + j * S.stride]
            for i in range(j, N if N < j + ndiag else j + ndiag):
                si = S.data[0][S.data[1] + i * S.stride]
                ptr = gsl_matrix_ptr(A, j, i - j & 18446744073709551615)
                ptr[0][ptr[1]] *= sj * si
        return 0

def cholesky_band_norm1(A):
    N = A.size1
    ndiag = A.size2
    if ndiag == 1:
        v = gsl_matrix_const_column(A, 0)
        idx = gsl_blas_idamax(v.vector)
        value = v.vector.data[0][v.vector.data[1] + idx * v.vector.stride]
    else:
        value = 0.0
        for j in range(N):
            ncol = ndiag if ndiag < N - j & 18446744073709551615 else N - j & 18446744073709551615
            v = gsl_matrix_const_subrow(A, j, 0, ncol)
            sum = gsl_blas_dasum(v.vector)
            k = j
            l = 1
            while k > 0 and l < ndiag:
                Akl = A.data[0][A.data[1] + (k := (k - 1 & 18446744073709551615)) * A.tda + ((l := (l + 1)) - 1)]
                sum += abs(Akl)
            value = value if value > sum else sum
    return value

def cholesky_band_Ainv(TransA, x, params):
    LLT = _ps(params, gsl_matrix)
    cblas_dtbsv(102, 122, 111, 131, LLT.size1, _i32(LLT.size2 - 1), LLT.data, LLT.tda, x.data, x.stride)
    cblas_dtbsv(102, 122, 112, 131, LLT.size1, _i32(LLT.size2 - 1), LLT.data, LLT.tda, x.data, x.stride)
    return 0
from ..cblas.dtbsv import cblas_dtbsv
from ..blas.blas import gsl_blas_dasum, gsl_blas_dscal, gsl_blas_dsyr, gsl_blas_idamax
from .._err import gsl_error
from ..linalg.cholesky import gsl_linalg_cholesky_invert
from ..linalg.condest import gsl_linalg_invnorm1
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_column, gsl_matrix_const_subcolumn, gsl_matrix_const_subrow, gsl_matrix_subdiagonal, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.minmax import gsl_vector_max
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_zero
