"""Translated from randist/wishart.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Timothée Flutre
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _log, _sqrt

def gsl_ran_wishart(r, df, L, result, work):
    if L.size1 != L.size2:
        gsl_error('L should be a square matrix', 20)
        return 20
    elif result.size1 != result.size2:
        gsl_error('result should be a square matrix', 20)
        return 20
    elif work.size1 != work.size2:
        gsl_error('work should be a square matrix', 20)
        return 20
    elif result.size1 != L.size1:
        gsl_error('incompatible dimensions of result matrix', 19)
        return 19
    elif work.size1 != L.size1:
        gsl_error('incompatible dimensions of work matrix', 19)
        return 19
    elif df <= L.size1 - 1 & 18446744073709551615:
        gsl_error('incompatible degrees of freedom', 1)
        return 1
    else:
        d = L.size1
        gsl_matrix_set_zero(work)
        for i in range(d):
            gsl_matrix_set(work, i, i, _sqrt(gsl_ran_chisq(r, df - i)))
            for j in range(i):
                gsl_matrix_set(work, i, j, gsl_ran_ugaussian(r))
        gsl_blas_dtrmm(141, 122, 111, 131, 1.0, L, work)
        gsl_blas_dsyrk(121, 111, 1.0, work, 0.0, result)
        for i in range(d):
            for j in range(i):
                gsl_matrix_set(result, i, j, result.data[0][result.data[1] + j * result.tda + i])
        return 0

def gsl_ran_wishart_log_pdf(X, L_X, df, L, result, work):
    if L.size1 != L.size2:
        gsl_error('L should be a square matrix', 20)
        return 20
    elif X.size1 != X.size2:
        gsl_error('X should be a square matrix', 20)
        return 20
    elif L_X.size1 != L_X.size2:
        gsl_error('L_X should be a square matrix', 20)
        return 20
    elif X.size1 != L.size1:
        gsl_error('incompatible dimensions of X matrix', 19)
        return 19
    elif L_X.size1 != L.size1:
        gsl_error('incompatible dimensions of L_X matrix', 19)
        return 19
    elif df <= L.size1 - 1 & 18446744073709551615:
        gsl_error('incompatible degrees of freedom', 1)
        return 1
    else:
        d = L.size1
        log_mv_Ga = (d * (d - 1) & 18446744073709551615) * 0.25 * _log(3.141592653589793)
        for i in range(d):
            log_mv_Ga += gsl_sf_lngamma((df - i + 1.0) * 0.5)
        log_det_V = _log(L.data[0][L.data[1] + 0 * L.tda + 0])
        for i in range(1, d):
            log_det_V += _log(L.data[0][L.data[1] + i * L.tda + i])
        log_det_V = 2.0 * log_det_V
        log_det_X = _log(L_X.data[0][L_X.data[1] + 0 * L_X.tda + 0])
        for i in range(1, d):
            log_det_X += _log(L_X.data[0][L_X.data[1] + i * L_X.tda + i])
        log_det_X = 2.0 * log_det_X
        status = gsl_linalg_cholesky_solve_mat(L, X, work)
        if status:
            return status
        tr_Vinv_X = work.data[0][work.data[1] + 0 * work.tda + 0]
        for i in range(1, d):
            tr_Vinv_X += work.data[0][work.data[1] + i * work.tda + i]
        result[0][result[1]] = -(0.5 * df * d) * _log(2.0) - 0.5 * df * log_det_V - log_mv_Ga + 0.5 * (df - d - 1.0) * log_det_X - 0.5 * tr_Vinv_X
        return 0

def gsl_ran_wishart_pdf(X, L_X, df, L, result, work):
    logpdf = [0.0]
    status = gsl_ran_wishart_log_pdf(X, L_X, df, L, (logpdf, 0), work)
    if status == 0:
        result[0][result[1]] = _exp(logpdf[0])
    return status
from ..blas.blas import gsl_blas_dsyrk, gsl_blas_dtrmm
from .._err import gsl_error
from ..linalg.cholesky import gsl_linalg_cholesky_solve_mat
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_zero
from ..randist.chisq import gsl_ran_chisq
from ..randist.gauss import gsl_ran_ugaussian
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
