"""Translated from linalg/ldlt.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _ps
from .._types import _gsl_vector_view, gsl_matrix

def gsl_linalg_ldlt_decomp(A):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('LDLT decomposition requires square matrix', 20)
        return 20
    else:
        work = _gsl_vector_view()
        v = _gsl_vector_view()
        if N == 1:
            return 0
        anorm = ldlt_norm1(A)
        a00 = A.data[0][A.data[1] + 0 * A.tda + 0]
        if a00 == 0.0:
            gsl_error('matrix is singular', 1)
            return 1
        v = gsl_matrix_subcolumn(A, 0, 1, N - 1 & 18446744073709551615)
        gsl_vector_scale(v.vector, 1.0 / a00 if a00 else _fdiv(1.0, a00))
        work = gsl_matrix_subrow(A, 0, 1, N - 1 & 18446744073709551615)
        for j in range(1, N):
            w = gsl_vector_subvector(work.vector, 0, j)
            ajj = A.data[0][A.data[1] + j * A.tda + j]
            dval = [0.0]
            for i in range(j):
                aii = A.data[0][A.data[1] + i * A.tda + i]
                aji = A.data[0][A.data[1] + j * A.tda + i]
                gsl_vector_set(w.vector, i, aji * aii)
            v = gsl_matrix_subrow(A, j, 0, j)
            gsl_blas_ddot(v.vector, w.vector, (dval, 0))
            ajj -= dval[0]
            if ajj == 0.0:
                gsl_error('matrix is singular', 1)
                return 1
            gsl_matrix_set(A, j, j, ajj)
            if j < N - 1 & 18446744073709551615:
                ajjinv = 1.0 / ajj if ajj else _fdiv(1.0, ajj)
                m = gsl_matrix_submatrix(A, j + 1, 0, N - j - 1 & 18446744073709551615, j)
                v = gsl_matrix_subcolumn(A, j, j + 1, N - j - 1 & 18446744073709551615)
                gsl_blas_dgemv(111, -ajjinv, m.matrix, w.vector, ajjinv, v.vector)
        gsl_matrix_set(A, 0, N - 1 & 18446744073709551615, anorm)
        return 0

def gsl_linalg_ldlt_solve(LDLT, b, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_ldlt_svx(LDLT, x)
        return status

def gsl_linalg_ldlt_svx(LDLT, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        diag = gsl_matrix_const_diagonal(LDLT)
        gsl_blas_dtrsv(122, 111, 132, LDLT, x)
        gsl_vector_div(x, diag.vector)
        gsl_blas_dtrsv(122, 112, 132, LDLT, x)
        return 0

def gsl_linalg_ldlt_rcond(LDLT, rcond, work):
    M = LDLT.size1
    N = LDLT.size2
    if M != N:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        Ainvnorm = [0.0]
        if N == 1:
            Anorm = abs(LDLT.data[0][LDLT.data[1] + 0 * LDLT.tda + 0])
        else:
            Anorm = LDLT.data[0][LDLT.data[1] + 0 * LDLT.tda + (N - 1 & 18446744073709551615)]
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        status = gsl_linalg_invnorm1(N, ldlt_Ainv, LDLT, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def ldlt_norm1(A):
    N = A.size1
    max_ = 0.0
    for j in range(N):
        v = gsl_matrix_const_subcolumn(A, j, j, N - j & 18446744073709551615)
        sum = gsl_blas_dasum(v.vector)
        for i in range(j):
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            sum += abs(Aij)
        if sum > max_:
            max_ = sum
    return max_

def ldlt_Ainv(TransA, x, params):
    A = _ps(params, gsl_matrix)
    diag = gsl_matrix_const_diagonal(A)
    status = gsl_blas_dtrsv(122, 111, 132, A, x)
    if status:
        return status
    gsl_vector_div(x, diag.vector)
    status = gsl_blas_dtrsv(122, 112, 132, A, x)
    if status:
        return status
    return 0
from ..blas.blas import gsl_blas_dasum, gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.condest import gsl_linalg_invnorm1
from ..matrix.rowcol import gsl_matrix_const_diagonal, gsl_matrix_const_subcolumn, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.oper import gsl_vector_div, gsl_vector_scale
from ..vector.copy import gsl_vector_memcpy
from ..vector.vector import gsl_vector_set
from ..vector.subvector import gsl_vector_subvector
