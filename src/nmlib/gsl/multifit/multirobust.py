"""Translated from multifit/multirobust.c of the GNU Scientific Library 2.9.
Copyright (C) 2013 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt
from .._types import _gsl_vector_view, gsl_multifit_robust_workspace

def gsl_multifit_robust_alloc(T, n, p):
    if n < p:
        gsl_error('observations n must be >= p', 4)
        return None
    w = gsl_multifit_robust_workspace()
    if w is None:
        gsl_error('failed to allocate space for multifit_robust struct', 8)
        return None
    w.n = n
    w.p = p
    w.type_ = T
    w.maxiter = 100
    w.tune = w.type_.tuning_default
    w.multifit_p = gsl_multifit_linear_alloc(n, p)
    if w.multifit_p is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for multifit_linear struct', 8)
        return None
    w.r = gsl_vector_alloc(n)
    if w.r is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for residuals', 8)
        return None
    w.weights = gsl_vector_alloc(n)
    if w.weights is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for weights', 8)
        return None
    w.c_prev = gsl_vector_alloc(p)
    if w.c_prev is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for c_prev', 8)
        return None
    w.resfac = gsl_vector_alloc(n)
    if w.resfac is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for residual factors', 8)
        return None
    w.psi = gsl_vector_alloc(n)
    if w.psi is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for psi', 8)
        return None
    w.dpsi = gsl_vector_alloc(n)
    if w.dpsi is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for dpsi', 8)
        return None
    w.QSI = gsl_matrix_alloc(p, p)
    if w.QSI is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for QSI', 8)
        return None
    w.D = gsl_vector_alloc(p)
    if w.D is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for D', 8)
        return None
    w.workn = gsl_vector_alloc(n)
    if w.workn is None:
        gsl_multifit_robust_free(w)
        gsl_error('failed to allocate space for workn', 8)
        return None
    w.stats.sigma_ols = 0.0
    w.stats.sigma_mad = 0.0
    w.stats.sigma_rob = 0.0
    w.stats.sigma = 0.0
    w.stats.Rsq = 0.0
    w.stats.adj_Rsq = 0.0
    w.stats.rmse = 0.0
    w.stats.sse = 0.0
    w.stats.dof = n - p & 18446744073709551615
    w.stats.weights = w.weights
    w.stats.r = w.r
    return w

def gsl_multifit_robust_free(w):
    if w.multifit_p is not None:
        gsl_multifit_linear_free(w.multifit_p)
    if w.r is not None:
        gsl_vector_free(w.r)
    if w.weights is not None:
        gsl_vector_free(w.weights)
    if w.c_prev is not None:
        gsl_vector_free(w.c_prev)
    if w.resfac is not None:
        gsl_vector_free(w.resfac)
    if w.psi is not None:
        gsl_vector_free(w.psi)
    if w.dpsi is not None:
        gsl_vector_free(w.dpsi)
    if w.QSI is not None:
        gsl_matrix_free(w.QSI)
    if w.D is not None:
        gsl_vector_free(w.D)
    if w.workn is not None:
        gsl_vector_free(w.workn)

def gsl_multifit_robust_tune(tune, w):
    w.tune = tune
    return 0

def gsl_multifit_robust_maxiter(maxiter, w):
    if w.maxiter == 0:
        gsl_error('maxiter must be greater than 0', 4)
        return 4
    else:
        w.maxiter = maxiter
        return 0

def gsl_multifit_robust_name(w):
    return w.type_.name

def gsl_multifit_robust_statistics(w):
    return w.stats

def gsl_multifit_robust_weights(r, wts, w):
    if r.size != wts.size:
        gsl_error('residual vector does not match weight vector size', 19)
        return 19
    else:
        sigma = robust_madsigma(r, w.p, wts)
        gsl_vector_memcpy(wts, r)
        if sigma > 0.0:
            gsl_vector_scale(wts, _fdiv(1.0, sigma * w.tune))
        s = w.type_.wfun(wts, wts)
        return s

def gsl_multifit_robust(X, y, c, cov, w):
    if X.size1 != y.size:
        gsl_error('number of observations in y does not match rows of matrix X', 19)
        return 19
    elif X.size2 != c.size:
        gsl_error('number of parameters c does not match columns of matrix X', 19)
        return 19
    elif cov.size1 != cov.size2:
        gsl_error('covariance matrix is not square', 20)
        return 20
    elif c.size != cov.size1:
        gsl_error('number of parameters does not match size of covariance matrix', 19)
        return 19
    elif X.size1 != w.n or X.size2 != w.p:
        gsl_error('size of workspace does not match size of observation matrix', 19)
        return 19
    else:
        chisq = [0.0]
        tol = 1.4901161193847656e-08
        converged = 0
        numit = 0
        n = y.size
        sigy = gsl_stats_sd(y.data, y.stride, n)
        sig_lower = 1e-06 * sigy
        if sig_lower == 0.0:
            sig_lower = 1.0
        s = gsl_multifit_linear(X, y, c, cov, (chisq, 0), w.multifit_p)
        if s:
            return s
        gsl_matrix_memcpy(w.QSI, w.multifit_p.QSI)
        gsl_vector_memcpy(w.D, w.multifit_p.D)
        s = gsl_linalg_SV_leverage(w.multifit_p.A, w.resfac)
        if s:
            return s
        for i in range(n):
            h = w.resfac.data[0][w.resfac.data[1] + i * w.resfac.stride]
            if h > 0.9999:
                h = 0.9999
            gsl_vector_set(w.resfac, i, _fdiv(1.0, _sqrt(1.0 - h)))
        s = gsl_multifit_linear_residuals(X, y, c, w.r)
        if s:
            return s
        w.stats.sigma_ols = _fdiv(gsl_blas_dnrm2(w.r), _sqrt(float(w.stats.dof)))
        while not converged and (numit := (numit + 1)) <= w.maxiter:
            s = gsl_vector_mul(w.r, w.resfac)
            if s:
                return s
            sig = robust_madsigma(w.r, w.p, w.workn)
            gsl_vector_scale(w.r, _fdiv(1.0, (sig if sig > sig_lower else sig_lower) * w.tune))
            s = w.type_.wfun(w.r, w.weights)
            if s:
                return s
            gsl_vector_memcpy(w.c_prev, c)
            s = gsl_multifit_wlinear(X, w.weights, y, c, cov, (chisq, 0), w.multifit_p)
            if s:
                return s
            s = gsl_multifit_linear_residuals(X, y, c, w.r)
            if s:
                return s
            converged = robust_test_convergence(w.c_prev, c, tol)
        w.stats.sigma_mad = robust_madsigma(w.r, w.p, w.workn)
        w.stats.sigma_rob = robust_robsigma(w.r, w.stats.sigma_mad, w.tune, w)
        w.stats.sigma = robust_sigma(w.stats.sigma_ols, w.stats.sigma_rob, w)
        w.stats.numit = numit
        dof = float(w.stats.dof)
        rnorm = w.stats.sigma * _sqrt(dof)
        ss_err = rnorm * rnorm
        ss_tot = gsl_stats_tss(y.data, y.stride, n)
        w.stats.Rsq = 1.0 - (ss_err / ss_tot if ss_tot else _fdiv(ss_err, ss_tot))
        w.stats.adj_Rsq = 1.0 - ((1.0 - w.stats.Rsq) * (float(n) - 1.0) / dof if dof else _fdiv((1.0 - w.stats.Rsq) * (float(n) - 1.0), dof))
        w.stats.rmse = _sqrt(ss_err / dof if dof else _fdiv(ss_err, dof))
        w.stats.sse = ss_err
        s = robust_covariance(w.stats.sigma, cov, w)
        if s:
            return s
        if numit > w.maxiter:
            gsl_error('maximum iterations exceeded', 11)
            return 11
        return s

def gsl_multifit_robust_est(x, c, cov, y, y_err):
    s = gsl_multifit_linear_est(x, c, cov, y, y_err)
    return s

def gsl_multifit_robust_residuals(X, y, c, r, w):
    if X.size1 != y.size:
        gsl_error('number of observations in y does not match rows of matrix X', 19)
        return 19
    elif X.size2 != c.size:
        gsl_error('number of parameters c does not match columns of matrix X', 19)
        return 19
    elif y.size != r.size:
        gsl_error('number of observations in y does not match number of residuals', 19)
        return 19
    else:
        sigma = w.stats.sigma
        s = gsl_multifit_linear_residuals(X, y, c, r)
        if s:
            return s
        for i in range(r.size):
            hfac = w.resfac.data[0][w.resfac.data[1] + i * w.resfac.stride]
            ri = gsl_vector_ptr(r, i)
            ri[0][ri[1]] *= hfac / sigma if sigma else _fdiv(hfac, sigma)
        return s

def robust_test_convergence(c_prev, c, tol):
    p = c.size
    for i in range(p):
        ai = c_prev.data[0][c_prev.data[1] + i * c_prev.stride]
        bi = c.data[0][c.data[1] + i * c.stride]
        if abs(bi - ai) > tol * (abs(ai) if abs(ai) > abs(bi) else abs(bi)):
            return 0
    return 1

def robust_madsigma(r, p, workn):
    n = r.size
    v1 = gsl_vector_subvector(workn, 0, n)
    v2 = _gsl_vector_view()
    for i in range(n):
        gsl_vector_set(v1.vector, i, abs(r.data[0][r.data[1] + i * r.stride]))
    gsl_sort_vector(v1.vector)
    v2 = gsl_vector_subvector(v1.vector, p - 1 & 18446744073709551615, n - p + 1 & 18446744073709551615)
    sigma = gsl_stats_median_from_sorted_data(v2.vector.data, v2.vector.stride, v2.vector.size) / 0.6745
    return sigma

def robust_robsigma(r, s, tune, w):
    n = w.n
    p = w.p
    st = s * tune
    gsl_vector_memcpy(w.workn, r)
    gsl_vector_mul(w.workn, w.resfac)
    gsl_vector_scale(w.workn, 1.0 / st if st else _fdiv(1.0, st))
    w.type_.wfun(w.workn, w.psi)
    w.type_.psi_deriv(w.workn, w.dpsi)
    gsl_vector_mul(w.psi, w.workn)
    a = gsl_stats_mean(w.dpsi.data, w.dpsi.stride, n)
    b = 0.0
    for i in range(n):
        psi_i = w.psi.data[0][w.psi.data[1] + i * w.psi.stride]
        resfac = w.resfac.data[0][w.resfac.data[1] + i * w.resfac.stride]
        fac = _fdiv(1.0, resfac * resfac)
        b += fac * psi_i * psi_i
    b = _fdiv(b, float(n - p & 18446744073709551615))
    lambda_ = 1.0 + (_fdiv(float(p), float(n)) * (1.0 - a) / a if a else _fdiv(_fdiv(float(p), float(n)) * (1.0 - a), a))
    sigma = lambda_ * _sqrt(b) * st / a if a else _fdiv(lambda_ * _sqrt(b) * st, a)
    return sigma

def robust_sigma(s_ols, s_rob, w):
    p = float(w.p)
    n = float(w.n)
    sigma = s_rob if s_rob > _sqrt(_fdiv(s_ols * s_ols * p * p + s_rob * s_rob * n, p * p + n)) else _sqrt(_fdiv(s_ols * s_ols * p * p + s_rob * s_rob * n, p * p + n))
    return sigma

def robust_covariance(sigma, cov, w):
    status = 0
    p = w.p
    s2 = sigma * sigma
    QSI = w.QSI
    D = w.D
    for i in range(p):
        row_i = gsl_matrix_row(QSI, i)
        d_i = D.data[0][D.data[1] + i * D.stride]
        for j in range(i, p):
            row_j = gsl_matrix_row(QSI, j)
            d_j = D.data[0][D.data[1] + j * D.stride]
            s = [0.0]
            gsl_blas_ddot(row_i.vector, row_j.vector, (s, 0))
            gsl_matrix_set(cov, i, j, _fdiv(s[0] * s2, d_i * d_j))
            gsl_matrix_set(cov, j, i, _fdiv(s[0] * s2, d_i * d_j))
    return status
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2
from .._err import gsl_error
from ..linalg.svd import gsl_linalg_SV_leverage
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.rowcol import gsl_matrix_row
from ..matrix.matrix import gsl_matrix_set
from ..multifit.multilinear import gsl_multifit_linear, gsl_multifit_linear_est, gsl_multifit_linear_residuals
from ..multifit.work import gsl_multifit_linear_alloc, gsl_multifit_linear_free
from ..multifit.multiwlinear import gsl_multifit_wlinear
from ..sort.sortvec import gsl_sort_vector
from ..statistics.mean import gsl_stats_mean
from ..statistics.median import gsl_stats_median_from_sorted_data
from ..statistics.variance import gsl_stats_sd, gsl_stats_tss
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul, gsl_vector_scale
from ..vector.subvector import gsl_vector_subvector
