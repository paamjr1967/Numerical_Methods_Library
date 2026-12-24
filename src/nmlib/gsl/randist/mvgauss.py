"""Translated from randist/mvgauss.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Timothée Flutre, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _log

def gsl_ran_multivariate_gaussian(r, mu, L, result):
    M = L.size1
    N = L.size2
    if M != N:
        gsl_error('requires square matrix', 20)
        return 20
    elif mu.size != M:
        gsl_error('incompatible dimension of mean vector with variance-covariance matrix', 19)
        return 19
    elif result.size != M:
        gsl_error('incompatible dimension of result vector', 19)
        return 19
    else:
        for i in range(M):
            gsl_vector_set(result, i, gsl_ran_ugaussian(r))
        gsl_blas_dtrmv(122, 111, 131, L, result)
        gsl_vector_add(result, mu)
        return 0

def gsl_ran_multivariate_gaussian_log_pdf(x, mu, L, result, work):
    M = L.size1
    N = L.size2
    if M != N:
        gsl_error('requires square matrix', 20)
        return 20
    elif mu.size != M:
        gsl_error('incompatible dimension of mean vector with variance-covariance matrix', 19)
        return 19
    elif x.size != M:
        gsl_error('incompatible dimension of quantile vector', 19)
        return 19
    elif work.size != M:
        gsl_error('incompatible dimension of work vector', 19)
        return 19
    else:
        quadForm = [0.0]
        for i in range(M):
            xi = x.data[0][x.data[1] + i * x.stride]
            mui = mu.data[0][mu.data[1] + i * mu.stride]
            gsl_vector_set(work, i, xi - mui)
        gsl_blas_dtrsv(122, 111, 131, L, work)
        gsl_blas_ddot(work, work, (quadForm, 0))
        logSqrtDetSigma = 0.0
        for i in range(M):
            Lii = L.data[0][L.data[1] + i * L.tda + i]
            logSqrtDetSigma += _log(Lii)
        result[0][result[1]] = -0.5 * quadForm[0] - logSqrtDetSigma - 0.5 * M * _log(6.283185307179586)
        return 0

def gsl_ran_multivariate_gaussian_pdf(x, mu, L, result, work):
    logpdf = [0.0]
    status = gsl_ran_multivariate_gaussian_log_pdf(x, mu, L, (logpdf, 0), work)
    if status == 0:
        result[0][result[1]] = _exp(logpdf[0])
    return status

def gsl_ran_multivariate_gaussian_mean(X, mu_hat):
    M = X.size1
    N = X.size2
    if N != mu_hat.size:
        gsl_error('mu_hat vector has wrong size', 19)
        return 19
    else:
        for j in range(N):
            c = gsl_matrix_const_column(X, j)
            mean = gsl_stats_mean(c.vector.data, c.vector.stride, M)
            gsl_vector_set(mu_hat, j, mean)
        return 0

def gsl_ran_multivariate_gaussian_vcov(X, sigma_hat):
    M = X.size1
    N = X.size2
    if sigma_hat.size1 != sigma_hat.size2:
        gsl_error('sigma_hat must be a square matrix', 20)
        return 20
    elif N != sigma_hat.size1:
        gsl_error('sigma_hat does not match X matrix dimensions', 19)
        return 19
    else:
        return multivar_vcov(X.data, N, X.tda, M, sigma_hat.data, sigma_hat.tda)

def multivar_vcov(data, d, tda, n, vcov, tda2):
    data_b, data_o = data or _N
    vcov_b, vcov_o = vcov or _N
    j1 = 0
    j2 = 0
    for j1 in range(d):
        vcov_b[vcov_o + (j1 * tda2 + j1)] = gsl_stats_variance((data_b, data_o + j1), tda, n)
        for j2 in range(j1 + 1, d):
            vcov_b[vcov_o + (j1 * tda2 + j2)] = gsl_stats_covariance((data_b, data_o + j1), tda, (data_b, data_o + j2), tda, n)
            vcov_b[vcov_o + (j2 * tda2 + j1)] = vcov_b[vcov_o + (j1 * tda2 + j2)]
    return 0
from ..blas.blas import gsl_blas_ddot, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_const_column
from ..matrix.matrix import gsl_matrix_get
from ..randist.gauss import gsl_ran_ugaussian
from ..statistics.covariance import gsl_stats_covariance
from ..statistics.mean import gsl_stats_mean
from ..statistics.variance import gsl_stats_variance
from ..vector.oper import gsl_vector_add
from ..vector.vector import gsl_vector_get, gsl_vector_set
