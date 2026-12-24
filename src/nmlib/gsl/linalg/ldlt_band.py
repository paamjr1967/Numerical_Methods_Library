"""Translated from linalg/ldlt_band.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _i32, _ps
from .._types import gsl_matrix

def gsl_linalg_ldlt_band_decomp(A):
    N = A.size1
    ndiag = A.size2
    if ndiag > N:
        gsl_error('invalid matrix dimensions', 19)
        return 19
    else:
        p = ndiag - 1 & 18446744073709551615
        kld = 1 if 1 > p else p
        if ndiag == 1:
            return 0
        Anorm = symband_norm1(A)
        gsl_matrix_set(A, N - 1 & 18446744073709551615, p, Anorm)
        for j in range(N - 1 & 18446744073709551615):
            ajj = A.data[0][A.data[1] + j * A.tda + 0]
            if ajj == 0.0:
                gsl_error('matrix is singular', 1)
                return 1
            lenv = p if p < N - j - 1 & 18446744073709551615 else N - j - 1 & 18446744073709551615
            if lenv > 0:
                v = gsl_matrix_subrow(A, j, 1, lenv)
                m = gsl_matrix_submatrix(A, j + 1, 0, lenv, lenv)
                gsl_blas_dscal(1.0 / ajj if ajj else _fdiv(1.0, ajj), v.vector)
                m.matrix.tda = kld & 18446744073709551615
                gsl_blas_dsyr(121, -ajj, v.vector, m.matrix)
        return 0

def gsl_linalg_ldlt_band_solve(LDLT, b, x):
    if LDLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LDLT.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_ldlt_band_svx(LDLT, x)
        return status

def gsl_linalg_ldlt_band_svx(LDLT, x):
    if LDLT.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        diag = gsl_matrix_const_column(LDLT, 0)
        cblas_dtbsv(102, 122, 111, 132, LDLT.size1, _i32(LDLT.size2 - 1), LDLT.data, LDLT.tda, x.data, x.stride)
        gsl_vector_div(x, diag.vector)
        cblas_dtbsv(102, 122, 112, 132, LDLT.size1, _i32(LDLT.size2 - 1), LDLT.data, LDLT.tda, x.data, x.stride)
        return 0

def gsl_linalg_ldlt_band_unpack(LDLT, L, D):
    N = LDLT.size1
    if N != L.size1:
        gsl_error('L matrix does not match LDLT dimensions', 19)
        return 19
    elif L.size1 != L.size2:
        gsl_error('L matrix is not square', 20)
        return 20
    elif N != D.size:
        gsl_error('D vector does not match LDLT dimensions', 19)
        return 19
    else:
        p = LDLT.size2 - 1 & 18446744073709551615
        diag = gsl_matrix_const_column(LDLT, 0)
        diagL = gsl_matrix_diagonal(L)
        gsl_vector_memcpy(D, diag.vector)
        for i in range(1, p + 1):
            v = gsl_matrix_const_subcolumn(LDLT, i, 0, N - i & 18446744073709551615)
            w = gsl_matrix_subdiagonal(L, i)
            gsl_vector_memcpy(w.vector, v.vector)
        gsl_vector_set_all(diagL.vector, 1.0)
        for i in range(p + 1, N):
            w = gsl_matrix_subdiagonal(L, i)
            gsl_vector_set_zero(w.vector)
        return 0

def gsl_linalg_ldlt_band_rcond(LDLT, rcond, work):
    N = LDLT.size1
    if work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        ndiag = LDLT.size2
        Ainvnorm = [0.0]
        if ndiag == 1:
            Anorm = symband_norm1(LDLT)
        else:
            Anorm = LDLT.data[0][LDLT.data[1] + (N - 1 & 18446744073709551615) * LDLT.tda + (ndiag - 1 & 18446744073709551615)]
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        status = gsl_linalg_invnorm1(N, ldlt_band_Ainv, LDLT, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def symband_norm1(A):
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

def ldlt_band_Ainv(TransA, x, params):
    LDLT = _ps(params, gsl_matrix)
    diag = gsl_matrix_const_column(LDLT, 0)
    cblas_dtbsv(102, 122, 111, 132, LDLT.size1, _i32(LDLT.size2 - 1), LDLT.data, LDLT.tda, x.data, x.stride)
    gsl_vector_div(x, diag.vector)
    cblas_dtbsv(102, 122, 112, 132, LDLT.size1, _i32(LDLT.size2 - 1), LDLT.data, LDLT.tda, x.data, x.stride)
    return 0
from ..cblas.dtbsv import cblas_dtbsv
from ..blas.blas import gsl_blas_dasum, gsl_blas_dscal, gsl_blas_dsyr, gsl_blas_idamax
from .._err import gsl_error
from ..linalg.condest import gsl_linalg_invnorm1
from ..matrix.rowcol import gsl_matrix_const_column, gsl_matrix_const_subcolumn, gsl_matrix_const_subrow, gsl_matrix_diagonal, gsl_matrix_subdiagonal, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.oper import gsl_vector_div
from ..vector.vector import gsl_vector_get
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all, gsl_vector_set_zero
