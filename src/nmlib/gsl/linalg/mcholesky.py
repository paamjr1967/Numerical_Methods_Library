"""Translated from linalg/mcholesky.c of the GNU Scientific Library 2.9.
Modified Cholesky Decomposition
Copyright (C) 2016 Patrick Alken
Modified Cholesky
Modified Cholesky LDLT decomposition of a symmetric positive
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt
from .._types import _gsl_vector_view

def cholesky_swap_rowcol(A, i, j):
    if i != j:
        N = A.size1
        if i < j:
            ii = i
            jj = j
        else:
            ii = j
            jj = i
        for k in range(ii):
            Aik = gsl_matrix_ptr(A, ii, k)
            Ajk = gsl_matrix_ptr(A, jj, k)
            tmp = Ajk[0][Ajk[1]]
            Ajk[0][Ajk[1]] = Aik[0][Aik[1]]
            Aik[0][Aik[1]] = tmp
        for k in range(ii + 1, jj):
            Ajk = gsl_matrix_ptr(A, jj, k)
            Aki = gsl_matrix_ptr(A, k, ii)
            tmp = Aki[0][Aki[1]]
            Aki[0][Aki[1]] = Ajk[0][Ajk[1]]
            Ajk[0][Ajk[1]] = tmp
        for k in range(jj + 1, N):
            Aki = gsl_matrix_ptr(A, k, ii)
            Akj = gsl_matrix_ptr(A, k, jj)
            tmp = Akj[0][Akj[1]]
            Akj[0][Akj[1]] = Aki[0][Aki[1]]
            Aki[0][Aki[1]] = tmp
        Aii = gsl_matrix_ptr(A, ii, ii)
        Ajj = gsl_matrix_ptr(A, jj, jj)
        tmp = Ajj[0][Ajj[1]]
        Ajj[0][Ajj[1]] = Aii[0][Aii[1]]
        Aii[0][Aii[1]] = tmp
    return 0

def gsl_linalg_mcholesky_decomp(A, p, E):
    N = A.size1
    if N != A.size2:
        gsl_error('LDLT decomposition requires square matrix', 20)
        return 20
    elif p.size != N:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    else:
        delta = 2.220446049250313e-16
        gamma = 0.0
        xi = 0.0
        diag = gsl_matrix_diagonal(A)
        gsl_matrix_transpose_tricpy(122, 132, A, A)
        gsl_permutation_init(p)
        for i in range(N):
            aii = A.data[0][A.data[1] + i * A.tda + i]
            gamma = gamma if gamma > abs(aii) else abs(aii)
            for j in range(i):
                aij = A.data[0][A.data[1] + i * A.tda + j]
                xi = xi if xi > abs(aij) else abs(aij)
        if N == 1:
            beta = (gamma if gamma > xi else xi) if (gamma if gamma > xi else xi) > 2.220446049250313e-16 else 2.220446049250313e-16
        else:
            nu = _sqrt(N * N - 1.0)
            beta = (gamma if gamma > (xi / nu if nu else _fdiv(xi, nu)) else xi / nu if nu else _fdiv(xi, nu)) if (gamma if gamma > (xi / nu if nu else _fdiv(xi, nu)) else xi / nu if nu else _fdiv(xi, nu)) > 2.220446049250313e-16 else 2.220446049250313e-16
        beta = _sqrt(beta)
        for j in range(N):
            thetaj = [0.0]
            w = _gsl_vector_view()
            w = gsl_vector_subvector(diag.vector, j, N - j & 18446744073709551615)
            q = mcholesky_maxabs(w.vector, None) + j
            gsl_permutation_swap(p, q, j)
            cholesky_swap_rowcol(A, q, j)
            if j < N - 1 & 18446744073709551615:
                w = gsl_matrix_subcolumn(A, j, j + 1, N - j - 1 & 18446744073709551615)
                mcholesky_maxabs(w.vector, (thetaj, 0))
            else:
                thetaj[0] = 0.0
            u = thetaj[0] / beta if beta else _fdiv(thetaj[0], beta)
            ajj = A.data[0][A.data[1] + j * A.tda + j]
            alpha = (delta if delta > abs(ajj) else abs(ajj)) if (delta if delta > abs(ajj) else abs(ajj)) > u * u else u * u
            alphainv = 1.0 / alpha if alpha else _fdiv(1.0, alpha)
            if j < N - 1 & 18446744073709551615:
                v = gsl_matrix_subcolumn(A, j, j + 1, N - j - 1 & 18446744073709551615)
                m = gsl_matrix_submatrix(A, j + 1, j + 1, N - j - 1 & 18446744073709551615, N - j - 1 & 18446744073709551615)
                gsl_blas_dsyr(122, -alphainv, v.vector, m.matrix)
                gsl_vector_scale(v.vector, alphainv)
            if E is not None:
                gsl_vector_set(E, j, alpha - ajj)
            gsl_matrix_set(A, j, j, alpha)
        if E is not None:
            gsl_permute_vector_inverse(p, E)
        return 0

def gsl_linalg_mcholesky_solve(LDLT, p, b, x):
    status = gsl_linalg_pcholesky_solve(LDLT, p, b, x)
    return status

def gsl_linalg_mcholesky_svx(LDLT, p, x):
    status = gsl_linalg_pcholesky_svx(LDLT, p, x)
    return status

def gsl_linalg_mcholesky_rcond(LDLT, p, rcond, work):
    status = gsl_linalg_pcholesky_rcond(LDLT, p, rcond, work)
    return status

def gsl_linalg_mcholesky_invert(LDLT, p, Ainv):
    status = gsl_linalg_pcholesky_invert(LDLT, p, Ainv)
    return status

def mcholesky_maxabs(v, maxabs):
    n = v.size
    idx = 0
    max_ = v.data[0][v.data[1] + idx * v.stride]
    for i in range(1, n):
        vi = v.data[0][v.data[1] + i * v.stride]
        absvi = abs(vi)
        if absvi > max_:
            max_ = absvi
            idx = i
    if maxabs is not None:
        maxabs[0][maxabs[1]] = max_
    return idx
from ..blas.blas import gsl_blas_dsyr
from .._err import gsl_error
from ..linalg.pcholesky import gsl_linalg_pcholesky_invert, gsl_linalg_pcholesky_rcond, gsl_linalg_pcholesky_solve, gsl_linalg_pcholesky_svx
from ..matrix.rowcol import gsl_matrix_diagonal, gsl_matrix_subcolumn
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.swap import gsl_matrix_transpose_tricpy
from ..permutation.init import gsl_permutation_init
from ..permutation.permutation import gsl_permutation_swap
from ..permutation.permute import gsl_permute_vector_inverse
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.oper import gsl_vector_scale
from ..vector.subvector import gsl_vector_subvector
