"""Translated from linalg/householdercomplex.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot

def gsl_linalg_complex_householder_transform(v):
    n = v.size
    if n == 1:
        alpha = gsl_vector_complex_get(v, 0)
        absa = gsl_complex_abs(alpha)
        beta_r = -(1 if alpha[0] >= 0.0 else -1) * absa
        tau = [0.0, 0.0]
        if beta_r == 0.0:
            tau[0] = 0.0
            tau[1] = 0.0
        else:
            tau[0] = (beta_r - alpha[0]) / beta_r if beta_r else _fdiv(beta_r - alpha[0], beta_r)
            tau[1] = -alpha[1] / beta_r if beta_r else _fdiv(-alpha[1], beta_r)
            beta = gsl_complex_rect(beta_r, 0.0)
            gsl_vector_complex_set(v, 0, beta)
        return tau
    else:
        tau = [0.0, 0.0]
        x = gsl_vector_complex_subvector(v, 1, n - 1 & 18446744073709551615)
        alpha = gsl_vector_complex_get(v, 0)
        absa = gsl_complex_abs(alpha)
        xnorm = gsl_blas_dznrm2(x.vector)
        if xnorm == 0.0 and alpha[1] == 0.0:
            zero = gsl_complex_rect(0.0, 0.0)
            return zero
        beta_r = -(1 if alpha[0] >= 0.0 else -1) * _hypot(absa, xnorm)
        tau[0] = (beta_r - alpha[0]) / beta_r if beta_r else _fdiv(beta_r - alpha[0], beta_r)
        tau[1] = -alpha[1] / beta_r if beta_r else _fdiv(-alpha[1], beta_r)
        amb = gsl_complex_sub_real(alpha, beta_r)
        s = gsl_complex_inverse(amb)
        gsl_blas_zscal(s, x.vector)
        beta = gsl_complex_rect(beta_r, 0.0)
        gsl_vector_complex_set(v, 0, beta)
        return tau

def gsl_linalg_complex_householder_hv(tau, v, w):
    N = v.size
    if tau[0] == 0.0 and tau[1] == 0.0:
        return 0
    if N == 1:
        w0 = gsl_vector_complex_get(w, 0)
        a = [0.0, 0.0]
        b = [0.0, 0.0]
        a[0] = 1.0 - tau[0]
        a[1] = -tau[1]
        b = gsl_complex_mul(a, w0)
        gsl_vector_complex_set(w, 0, b)
    else:
        z0 = gsl_vector_complex_get(w, 0)
        z1 = [0.0, 0.0]
        z = [0.0, 0.0]
        tz = [0.0, 0.0]
        ntz = [0.0, 0.0]
        v1 = gsl_vector_complex_const_subvector(v, 1, N - 1 & 18446744073709551615)
        w1 = gsl_vector_complex_subvector(w, 1, N - 1 & 18446744073709551615)
        gsl_blas_zdotc(v1.vector, w1.vector, (z1, 0))
        z = gsl_complex_add(z0, z1)
        tz = gsl_complex_mul(tau, z)
        ntz = gsl_complex_negative(tz)
        w0 = gsl_vector_complex_get(w, 0)
        w0ntz = gsl_complex_add(w0, ntz)
        gsl_vector_complex_set(w, 0, w0ntz)
        gsl_blas_zaxpy(ntz, v1.vector, w1.vector)
    return 0

def gsl_linalg_complex_householder_left(tau, v, A, work):
    M = A.size1
    N = A.size2
    if v.size != M:
        gsl_error('matrix must match Householder vector dimensions', 19)
        return 19
    elif work.size != N:
        gsl_error('workspace must match matrix', 19)
        return 19
    else:
        v0 = [0.0, 0.0]
        mtau = [0.0, 0.0]
        if tau[0] == 0.0 and tau[1] == 0.0:
            return 0
        v0 = gsl_vector_complex_get(v, 0)
        v.data[0][v.data[1]] = 1.0
        v.data[0][v.data[1] + 1] = 0.0
        gsl_blas_zgemv(113, gsl_complex_rect(1.0, 0.0), A, v, gsl_complex_rect(0.0, 0.0), work)
        mtau[0] = -tau[0]
        mtau[1] = -tau[1]
        gsl_blas_zgerc(mtau, v, work, A)
        v.data[0][v.data[1]] = v0[0]
        v.data[0][v.data[1] + 1] = v0[1]
        return 0

def gsl_linalg_complex_householder_hm(tau, v, A):
    if tau[0] == 0.0 and tau[1] == 0.0:
        return 0
    for j in range(A.size2):
        tauwj = [0.0, 0.0]
        wj = gsl_matrix_complex_get(A, 0, j)
        for i in range(1, A.size1):
            Aij = gsl_matrix_complex_get(A, i, j)
            vi = gsl_vector_complex_get(v, i)
            Av = gsl_complex_mul(Aij, gsl_complex_conjugate(vi))
            wj = gsl_complex_add(wj, Av)
        tauwj = gsl_complex_mul(tau, wj)
        A0j = gsl_matrix_complex_get(A, 0, j)
        Atw = gsl_complex_sub(A0j, tauwj)
        gsl_matrix_complex_set(A, 0, j, Atw)
        for i in range(1, A.size1):
            vi = gsl_vector_complex_get(v, i)
            tauvw = gsl_complex_mul(vi, tauwj)
            Aij = gsl_matrix_complex_get(A, i, j)
            Atwv = gsl_complex_sub(Aij, tauvw)
            gsl_matrix_complex_set(A, i, j, Atwv)
    return 0

def gsl_linalg_complex_householder_mh(tau, v, A):
    if tau[0] == 0.0 and tau[1] == 0.0:
        return 0
    for i in range(A.size1):
        tauwi = [0.0, 0.0]
        Ai0 = gsl_matrix_complex_get(A, i, 0)
        wi = list(Ai0)
        for j in range(1, A.size2):
            Aij = gsl_matrix_complex_get(A, i, j)
            vj = gsl_vector_complex_get(v, j)
            Av = gsl_complex_mul(Aij, vj)
            wi = gsl_complex_add(wi, Av)
        tauwi = gsl_complex_mul(tau, wi)
        Atw = gsl_complex_sub(Ai0, tauwi)
        gsl_matrix_complex_set(A, i, 0, Atw)
        for j in range(1, A.size2):
            vj = gsl_vector_complex_get(v, j)
            tauwv = gsl_complex_mul(gsl_complex_conjugate(vj), tauwi)
            Aij = gsl_matrix_complex_get(A, i, j)
            Atwv = gsl_complex_sub(Aij, tauwv)
            gsl_matrix_complex_set(A, i, j, Atwv)
    return 0
from ..blas.blas import gsl_blas_dznrm2, gsl_blas_zaxpy, gsl_blas_zdotc, gsl_blas_zgemv, gsl_blas_zgerc, gsl_blas_zscal
from ..complex.math import gsl_complex_abs, gsl_complex_add, gsl_complex_conjugate, gsl_complex_inverse, gsl_complex_mul, gsl_complex_negative, gsl_complex_sub, gsl_complex_sub_real
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_set
from ..vector.subvector import gsl_vector_complex_const_subvector, gsl_vector_complex_subvector
from ..vector.vector import gsl_vector_complex_get, gsl_vector_complex_set
