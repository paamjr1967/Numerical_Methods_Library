"""Translated from multifit/covar.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_multifit_covar(J, epsrel, covar):
    m = J.size1
    n = J.size2
    if m < n:
        gsl_error('Jacobian be rectangular M x N with M >= N', 19)
        return 19
    if covar.size1 != covar.size2 or covar.size1 != n:
        gsl_error('covariance matrix must be square and match second dimension of jacobian', 19)
        return 19
    r = gsl_matrix_alloc(m, n)
    tau = gsl_vector_alloc(n)
    perm = gsl_permutation_alloc(n)
    norm = gsl_vector_alloc(n)
    signum = [0]
    gsl_matrix_memcpy(r, J)
    gsl_linalg_QRPT_decomp(r, tau, perm, (signum, 0), norm)
    status = gsl_multifit_covar_QRPT(r, perm, epsrel, covar)
    gsl_matrix_free(r)
    gsl_permutation_free(perm)
    gsl_vector_free(tau)
    gsl_vector_free(norm)
    return status

def gsl_multifit_covar_QRPT(r, perm, epsrel, covar):
    tolr = epsrel * abs(r.data[0][r.data[1] + 0 * r.tda + 0])
    n = r.size2
    kmax = 0
    for k in range(n):
        rkk = r.data[0][r.data[1] + k * r.tda + k]
        if abs(rkk) <= tolr:
            break
        gsl_matrix_set(r, k, k, 1.0 / rkk if rkk else _fdiv(1.0, rkk))
        for j in range(k):
            t = r.data[0][r.data[1] + j * r.tda + k] / rkk if rkk else _fdiv(r.data[0][r.data[1] + j * r.tda + k], rkk)
            gsl_matrix_set(r, j, k, 0.0)
            for i in range(j + 1):
                rik = r.data[0][r.data[1] + i * r.tda + k]
                rij = r.data[0][r.data[1] + i * r.tda + j]
                gsl_matrix_set(r, i, k, rik - t * rij)
        kmax = k
    for k in range(kmax + 1):
        for j in range(k):
            rjk = r.data[0][r.data[1] + j * r.tda + k]
            for i in range(j + 1):
                rij = r.data[0][r.data[1] + i * r.tda + j]
                rik = r.data[0][r.data[1] + i * r.tda + k]
                gsl_matrix_set(r, i, j, rij + rjk * rik)
        t = r.data[0][r.data[1] + k * r.tda + k]
        for i in range(k + 1):
            rik = r.data[0][r.data[1] + i * r.tda + k]
            gsl_matrix_set(r, i, k, t * rik)
    for j in range(n):
        pj = perm.data[0][perm.data[1] + j]
        for i in range(j + 1):
            pi = perm.data[0][perm.data[1] + i]
            if j > kmax:
                gsl_matrix_set(r, i, j, 0.0)
                rij = 0.0
            else:
                rij = r.data[0][r.data[1] + i * r.tda + j]
            if pi > pj:
                gsl_matrix_set(r, pi, pj, rij)
            elif pi < pj:
                gsl_matrix_set(r, pj, pi, rij)
        rjj = r.data[0][r.data[1] + j * r.tda + j]
        gsl_matrix_set(covar, pj, pj, rjj)
    for j in range(n):
        for i in range(j):
            rji = r.data[0][r.data[1] + j * r.tda + i]
            gsl_matrix_set(covar, j, i, rji)
            gsl_matrix_set(covar, i, j, rji)
    return 0
from .._err import gsl_error
from ..linalg.qrpt import gsl_linalg_QRPT_decomp
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..permutation.inline import gsl_permutation_get
from ..vector.init import gsl_vector_alloc, gsl_vector_free
