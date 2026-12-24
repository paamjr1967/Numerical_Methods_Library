"""Translated from linalg/condest.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _ps
from .._types import gsl_matrix

def gsl_linalg_tri_rcond(Uplo, A, rcond, work):
    return condest_tri_rcond(Uplo, A, rcond, work)

def gsl_linalg_invnorm1(N, Ainvx, params, Ainvnorm, work):
    if work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        maxit = 5
        x = gsl_vector_subvector(work, 0, N)
        v = gsl_vector_subvector(work, N, N)
        xi = gsl_vector_subvector(work, 2 * N, N)
        for i in range(N):
            gsl_vector_set(x.vector, i, _fdiv(1.0, float(N)))
        gsl_vector_memcpy(v.vector, x.vector)
        Ainvx(111, v.vector, params)
        gamma = gsl_blas_dasum(v.vector)
        for i in range(N):
            vi = v.vector.data[0][v.vector.data[1] + i * v.vector.stride]
            gsl_vector_set(xi.vector, i, float(1 if vi >= 0.0 else -1))
        gsl_vector_memcpy(x.vector, xi.vector)
        Ainvx(112, x.vector, params)
        for k in range(maxit):
            j = gsl_blas_idamax(x.vector)
            gsl_vector_set_zero(v.vector)
            gsl_vector_set(v.vector, j, 1.0)
            Ainvx(111, v.vector, params)
            gamma_old = gamma
            gamma = gsl_blas_dasum(v.vector)
            if condest_same_sign(v.vector, xi.vector) or gamma < gamma_old:
                break
            for i in range(N):
                vi = v.vector.data[0][v.vector.data[1] + i * v.vector.stride]
                gsl_vector_set(xi.vector, i, float(1 if vi >= 0.0 else -1))
            gsl_vector_memcpy(x.vector, xi.vector)
            Ainvx(112, x.vector, params)
        temp = 1.0
        for i in range(N):
            term = 1.0 + _fdiv(float(i), N - 1.0)
            gsl_vector_set(x.vector, i, temp * term)
            temp = -temp
        Ainvx(111, x.vector, params)
        temp = _fdiv(2.0 * gsl_blas_dasum(x.vector), 3.0 * N)
        if temp > gamma:
            gsl_vector_memcpy(v.vector, x.vector)
            gamma = temp
        Ainvnorm[0][Ainvnorm[1]] = gamma
        return 0

def condest_tri_rcond(Uplo, A, rcond, work):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        Anorm = condest_tri_norm1(Uplo, A)
        Ainvnorm = [0.0]
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        if Uplo == 121:
            status = gsl_linalg_invnorm1(N, condest_invtriu, A, (Ainvnorm, 0), work)
        else:
            status = gsl_linalg_invnorm1(N, condest_invtril, A, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def condest_tri_norm1(Uplo, A):
    N = A.size2
    max_ = 0.0
    if Uplo == 121:
        for j in range(N):
            sum = 0.0
            for i in range(j + 1):
                Aij = A.data[0][A.data[1] + i * A.tda + j]
                sum += abs(Aij)
            max_ = max_ if max_ > sum else sum
    else:
        for j in range(N):
            sum = 0.0
            for i in range(j, N):
                Aij = A.data[0][A.data[1] + i * A.tda + j]
                sum += abs(Aij)
            max_ = max_ if max_ > sum else sum
    return max_

def condest_same_sign(x, y):
    n = x.size
    for i in range(n):
        xi = x.data[0][x.data[1] + i * x.stride]
        yi = y.data[0][y.data[1] + i * y.stride]
        if (1 if xi >= 0.0 else -1) != (1 if yi >= 0.0 else -1):
            return 0
    return 1

def condest_invtriu(TransA, x, params):
    A = _ps(params, gsl_matrix)
    return gsl_blas_dtrsv(121, TransA, 131, A, x)

def condest_invtril(TransA, x, params):
    A = _ps(params, gsl_matrix)
    return gsl_blas_dtrsv(122, TransA, 131, A, x)

def gsl_linalg_tri_upper_rcond(A, rcond, work):
    status = condest_tri_rcond(121, A, rcond, work)
    return status

def gsl_linalg_tri_lower_rcond(A, rcond, work):
    status = condest_tri_rcond(122, A, rcond, work)
    return status
from ..blas.blas import gsl_blas_dasum, gsl_blas_dtrsv, gsl_blas_idamax
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_zero
from ..vector.subvector import gsl_vector_subvector
