"""Translated from linalg/hh.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt

def gsl_linalg_HH_solve(A, b, x):
    M = A.size1
    N = A.size2
    if M < N:
        gsl_error('System is underdetermined', 4)
        return 4
    elif b.size != M:
        gsl_error('matrix size1 must match vector b size', 19)
        return 19
    elif x.size != N:
        gsl_error('matrix size2 must match solution vector x size', 19)
        return 19
    elif M == N:
        gsl_vector_memcpy(x, b)
        return gsl_linalg_HH_svx(A, x)
    else:
        work = gsl_vector_alloc(M)
        if work is None:
            gsl_error('could not allocate memory for workspace', 8)
            return 8
        gsl_vector_memcpy(work, b)
        status = gsl_linalg_HH_svx(A, work)
        if status == 0:
            w = gsl_vector_const_subvector(work, 0, N)
            gsl_vector_memcpy(x, w.vector)
        gsl_vector_free(work)
        return status

def gsl_linalg_HH_svx(A, x):
    if A.size1 < A.size2:
        gsl_error('System is underdetermined', 4)
        return 4
    elif A.size1 != x.size:
        gsl_error('matrix size1 must match vector size', 19)
        return 19
    else:
        M = A.size1
        N = A.size2
        d = ([0.0] * N, 0)
        d_b, d_o = d or _N
        if d is None:
            gsl_error('could not allocate memory for workspace', 8)
            return 8
        for i in range(N):
            aii = A.data[0][A.data[1] + i * A.tda + i]
            max_norm = 0.0
            r = 0.0
            for k in range(i, M):
                aki = A.data[0][A.data[1] + k * A.tda + i]
                r += aki * aki
            if r == 0.0:
                gsl_error('matrix is rank deficient', 21)
                return 21
            alpha = _sqrt(r) * (1 if aii >= 0.0 else -1)
            ak = _fdiv(1.0, r + alpha * aii)
            gsl_matrix_set(A, i, i, aii + alpha)
            d_b[d_o + i] = -alpha
            for k in range(i + 1, N):
                norm = 0.0
                f = 0.0
                for j in range(i, M):
                    ajk = A.data[0][A.data[1] + j * A.tda + k]
                    aji = A.data[0][A.data[1] + j * A.tda + i]
                    norm += ajk * ajk
                    f += ajk * aji
                max_norm = max_norm if max_norm > norm else norm
                f *= ak
                for j in range(i, M):
                    ajk = A.data[0][A.data[1] + j * A.tda + k]
                    aji = A.data[0][A.data[1] + j * A.tda + i]
                    gsl_matrix_set(A, j, k, ajk - f * aji)
            if abs(alpha) < 4.440892098500626e-16 * _sqrt(max_norm):
                gsl_error('apparent singularity detected', 21)
                return 21
            f = 0.0
            for j in range(i, M):
                f += x.data[0][x.data[1] + j * x.stride] * A.data[0][A.data[1] + j * A.tda + i]
            f *= ak
            for j in range(i, M):
                xj = x.data[0][x.data[1] + j * x.stride]
                aji = A.data[0][A.data[1] + j * A.tda + i]
                gsl_vector_set(x, j, xj - f * aji)
        for i in range(N - 1, -1, -1):
            xi = x.data[0][x.data[1] + i * x.stride]
            sum = 0.0
            for k in range(i + 1, N):
                sum += A.data[0][A.data[1] + i * A.tda + k] * x.data[0][x.data[1] + k * x.stride]
            gsl_vector_set(x, i, _fdiv(xi - sum, d_b[d_o + i]))
        return 0
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.subvector import gsl_vector_const_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
