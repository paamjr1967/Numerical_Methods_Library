"""Translated from eigen/jacobi.c of the GNU Scientific Library 2.9.
Copyright (C) 2004, 2007 Brian Gough, Gerard Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot, _sqrt

def symschur2(A, p, q, c, s):
    Apq = A.data[0][A.data[1] + p * A.tda + q]
    if Apq != 0.0:
        App = A.data[0][A.data[1] + p * A.tda + p]
        Aqq = A.data[0][A.data[1] + q * A.tda + q]
        tau = _fdiv(Aqq - App, 2.0 * Apq)
        if tau >= 0.0:
            t = _fdiv(1.0, tau + _hypot(1.0, tau))
        else:
            t = _fdiv(-1.0, -tau + _hypot(1.0, tau))
        c1 = _fdiv(1.0, _hypot(1.0, t))
        c[0][c[1]] = c1
        s[0][s[1]] = t * c1
    else:
        c[0][c[1]] = 1.0
        s[0][s[1]] = 0.0
    return abs(Apq)

def apply_jacobi_L(A, p, q, c, s):
    N = A.size2
    for j in range(N):
        Apj = A.data[0][A.data[1] + p * A.tda + j]
        Aqj = A.data[0][A.data[1] + q * A.tda + j]
        gsl_matrix_set(A, p, j, Apj * c - Aqj * s)
        gsl_matrix_set(A, q, j, Apj * s + Aqj * c)

def apply_jacobi_R(A, p, q, c, s):
    M = A.size1
    for i in range(M):
        Aip = A.data[0][A.data[1] + i * A.tda + p]
        Aiq = A.data[0][A.data[1] + i * A.tda + q]
        gsl_matrix_set(A, i, p, Aip * c - Aiq * s)
        gsl_matrix_set(A, i, q, Aip * s + Aiq * c)

def norm(A):
    M = A.size1
    N = A.size2
    sum = 0.0
    scale = 0.0
    ssq = 1.0
    for i in range(M):
        for j in range(N):
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            if i == j:
                continue
            if Aij != 0.0:
                ax = abs(Aij)
                if scale < ax:
                    ssq = 1.0 + ssq * (scale / ax if ax else _fdiv(scale, ax)) * (scale / ax if ax else _fdiv(scale, ax))
                    scale = ax
                else:
                    ssq += (ax / scale if scale else _fdiv(ax, scale)) * (ax / scale if scale else _fdiv(ax, scale))
    sum = scale * _sqrt(ssq)
    return sum

def gsl_eigen_jacobi(a, eval, evec, max_rot, nrot):
    M = a.size1
    N = a.size2
    redsum = 0.0
    if M != N:
        gsl_error('eigenproblem requires square matrix', 20)
        return 20
    elif M != evec.size1 or M != evec.size2:
        gsl_error('eigenvector matrix must match input matrix', 19)
        return 19
    elif M != eval.size:
        gsl_error('eigenvalue vector must match input matrix', 19)
        return 19
    gsl_vector_set_zero(eval)
    gsl_matrix_set_identity(evec)
    for i in range(max_rot):
        nrm = norm(a)
        if nrm == 0.0:
            break
        for p in range(N):
            for q in range(p + 1, N):
                c = [0.0]
                s = [0.0]
                red = symschur2(a, p, q, (c, 0), (s, 0))
                redsum += red
                apply_jacobi_L(a, p, q, c[0], s[0])
                apply_jacobi_R(a, p, q, c[0], s[0])
                apply_jacobi_R(evec, p, q, c[0], s[0])
    else:
        i = max(0, max_rot)
    nrot[0][nrot[1]] = i
    for p in range(N):
        ep = a.data[0][a.data[1] + p * a.tda + p]
        gsl_vector_set(eval, p, ep)
    if i == max_rot:
        return 11
    return 0

def gsl_eigen_invert_jacobi(a, ainv, max_rot):
    if a.size1 != a.size2 or ainv.size1 != ainv.size2:
        gsl_error('jacobi method requires square matrix', 20)
        return 20
    elif a.size1 != ainv.size2:
        gsl_error('inverse matrix must match input matrix', 19)
        return 19
    n = a.size2
    nrot = [0]
    eval = gsl_vector_alloc(n)
    evec = gsl_matrix_alloc(n, n)
    tmp = gsl_matrix_alloc(n, n)
    gsl_matrix_memcpy(tmp, a)
    status = gsl_eigen_jacobi(tmp, eval, evec, max_rot, (nrot, 0))
    for i in range(n):
        for j in range(n):
            ainv_ij = 0.0
            for k in range(n):
                f = _fdiv(1.0, eval.data[0][eval.data[1] + k * eval.stride])
                vik = evec.data[0][evec.data[1] + i * evec.tda + k]
                vjk = evec.data[0][evec.data[1] + j * evec.tda + k]
                ainv_ij += vik * vjk * f
            gsl_matrix_set(ainv, i, j, ainv_ij)
    gsl_vector_free(eval)
    gsl_matrix_free(evec)
    gsl_matrix_free(tmp)
    if status:
        return status
    else:
        return 0
from .._err import gsl_error
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_identity
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
