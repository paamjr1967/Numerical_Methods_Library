"""Translated from linalg/householder.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004, 2007, 2010 Gerard Jungman, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot

def gsl_linalg_householder_transform(v):
    n = v.size
    if n == 1:
        return 0.0
    else:
        x = gsl_vector_subvector(v, 1, n - 1 & 18446744073709551615)
        xnorm = gsl_blas_dnrm2(x.vector)
        if xnorm == 0.0:
            return 0.0
        alpha = v.data[0][v.data[1] + 0 * v.stride]
        beta = -(1 if alpha >= 0.0 else -1) * _hypot(alpha, xnorm)
        tau = (beta - alpha) / beta if beta else _fdiv(beta - alpha, beta)
        s = alpha - beta
        if abs(s) > 2.2250738585072014e-308:
            gsl_blas_dscal(1.0 / s if s else _fdiv(1.0, s), x.vector)
            gsl_vector_set(v, 0, beta)
        else:
            gsl_blas_dscal(2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s), x.vector)
            gsl_blas_dscal(4503599627370496.0, x.vector)
            gsl_vector_set(v, 0, beta)
        return tau

def gsl_linalg_householder_transform2(alpha, v):
    n = v.size
    if n == 1:
        return 0.0
    else:
        x = gsl_vector_subvector(v, 0, n - 1 & 18446744073709551615)
        xnorm = gsl_blas_dnrm2(x.vector)
        if xnorm == 0.0:
            return 0.0
        beta = -(1 if alpha[0][alpha[1]] >= 0.0 else -1) * _hypot(alpha[0][alpha[1]], xnorm)
        tau = (beta - alpha[0][alpha[1]]) / beta if beta else _fdiv(beta - alpha[0][alpha[1]], beta)
        s = alpha[0][alpha[1]] - beta
        if abs(s) > 2.2250738585072014e-308:
            gsl_blas_dscal(1.0 / s if s else _fdiv(1.0, s), x.vector)
            alpha[0][alpha[1]] = beta
        else:
            gsl_blas_dscal(2.220446049250313e-16 / s if s else _fdiv(2.220446049250313e-16, s), x.vector)
            gsl_blas_dscal(4503599627370496.0, x.vector)
            alpha[0][alpha[1]] = beta
        return tau

def gsl_linalg_householder_hm(tau, v, A):
    if tau == 0.0:
        return 0
    for j in range(A.size2):
        wj = A.data[0][A.data[1] + 0 * A.tda + j]
        for i in range(1, A.size1):
            wj += A.data[0][A.data[1] + i * A.tda + j] * v.data[0][v.data[1] + i * v.stride]
        A0j = A.data[0][A.data[1] + 0 * A.tda + j]
        gsl_matrix_set(A, 0, j, A0j - tau * wj)
        for i in range(1, A.size1):
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            vi = v.data[0][v.data[1] + i * v.stride]
            gsl_matrix_set(A, i, j, Aij - tau * vi * wj)
    return 0

def gsl_linalg_householder_mh(tau, v, A):
    if tau == 0.0:
        return 0
    for i in range(A.size1):
        wi = A.data[0][A.data[1] + i * A.tda + 0]
        for j in range(1, A.size2):
            wi += A.data[0][A.data[1] + i * A.tda + j] * v.data[0][v.data[1] + j * v.stride]
        Ai0 = A.data[0][A.data[1] + i * A.tda + 0]
        gsl_matrix_set(A, i, 0, Ai0 - tau * wi)
        for j in range(1, A.size2):
            vj = v.data[0][v.data[1] + j * v.stride]
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            gsl_matrix_set(A, i, j, Aij - tau * wi * vj)
    return 0

def gsl_linalg_householder_hv(tau, v, w):
    N = v.size
    if tau == 0.0:
        return 0
    w0 = w.data[0][w.data[1] + 0 * w.stride]
    d1 = [0.0]
    v1 = gsl_vector_const_subvector(v, 1, N - 1 & 18446744073709551615)
    w1 = gsl_vector_subvector(w, 1, N - 1 & 18446744073709551615)
    gsl_blas_ddot(v1.vector, w1.vector, (d1, 0))
    d = w0 + d1[0]
    gsl_vector_set(w, 0, w0 - tau * d)
    gsl_blas_daxpy(-tau * d, v1.vector, w1.vector)
    return 0

def gsl_linalg_householder_left(tau, v, A, work):
    M = A.size1
    N = A.size2
    if v.size != M:
        gsl_error('matrix must match Householder vector dimensions', 19)
        return 19
    elif work.size != N:
        gsl_error('workspace must match matrix', 19)
        return 19
    else:
        if tau == 0.0:
            return 0
        gsl_blas_dgemv(112, 1.0, A, v, 0.0, work)
        gsl_blas_dger(-tau, v, work, A)
        return 0

def gsl_linalg_householder_right(tau, v, A, work):
    M = A.size1
    N = A.size2
    if v.size != N:
        gsl_error('matrix must match Householder vector dimensions', 19)
        return 19
    elif work.size != M:
        gsl_error('workspace must match matrix', 19)
        return 19
    else:
        if tau == 0.0:
            return 0
        v0 = v.data[0][v.data[1] + 0 * v.stride]
        v.data[0][v.data[1]] = 1.0
        gsl_blas_dgemv(111, 1.0, A, v, 0.0, work)
        gsl_blas_dger(-tau, work, v, A)
        v.data[0][v.data[1]] = v0
        return 0

def gsl_linalg_householder_hm1(tau, A):
    if tau == 0.0:
        gsl_matrix_set(A, 0, 0, 1.0)
        for j in range(1, A.size2):
            gsl_matrix_set(A, 0, j, 0.0)
        for i in range(1, A.size1):
            gsl_matrix_set(A, i, 0, 0.0)
        return 0
    for j in range(1, A.size2):
        wj = 0.0
        for i in range(1, A.size1):
            vi = A.data[0][A.data[1] + i * A.tda + 0]
            wj += A.data[0][A.data[1] + i * A.tda + j] * vi
        gsl_matrix_set(A, 0, j, -tau * wj)
        for i in range(1, A.size1):
            vi = A.data[0][A.data[1] + i * A.tda + 0]
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            gsl_matrix_set(A, i, j, Aij - tau * vi * wj)
    for i in range(1, A.size1):
        vi = A.data[0][A.data[1] + i * A.tda + 0]
        gsl_matrix_set(A, i, 0, -tau * vi)
    gsl_matrix_set(A, 0, 0, 1.0 - tau)
    return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dger, gsl_blas_dnrm2, gsl_blas_dscal
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..vector.subvector import gsl_vector_const_subvector, gsl_vector_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_set
