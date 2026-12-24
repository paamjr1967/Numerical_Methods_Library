"""Translated from multifit/fdfridge.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _ps
from .._types import gsl_multifit_fdfridge

def gsl_multifit_fdfridge_alloc(T, n, p):
    work = gsl_multifit_fdfridge()
    if work is None:
        gsl_error('failed to allocate workspace', 8)
        return None
    work.s = gsl_multifit_fdfsolver_alloc(T, n + p, p)
    if work.s is None:
        gsl_multifit_fdfridge_free(work)
        gsl_error('failed to allocate space for fdfsolver', 8)
        return None
    work.wts = gsl_vector_alloc(n + p)
    if work.wts is None:
        gsl_multifit_fdfridge_free(work)
        gsl_error('failed to allocate space for weight vector', 8)
        return None
    work.f = gsl_vector_alloc(n)
    if work.f is None:
        gsl_multifit_fdfridge_free(work)
        gsl_error('failed to allocate space for f vector', 8)
        return None
    work.n = n
    work.p = p
    work.lambda_ = 0.0
    gsl_vector_set_all(work.wts, 1.0)
    return work

def gsl_multifit_fdfridge_free(work):
    if work.s is not None:
        gsl_multifit_fdfsolver_free(work.s)
    if work.wts is not None:
        gsl_vector_free(work.wts)
    if work.f is not None:
        gsl_vector_free(work.f)

def gsl_multifit_fdfridge_name(w):
    return gsl_multifit_fdfsolver_name(w.s)

def gsl_multifit_fdfridge_position(w):
    return gsl_multifit_fdfsolver_position(w.s)

def gsl_multifit_fdfridge_residual(w):
    return gsl_multifit_fdfsolver_residual(w.s)

def gsl_multifit_fdfridge_niter(w):
    return w.s.niter

def gsl_multifit_fdfridge_set(w, f, x, lambda_):
    return gsl_multifit_fdfridge_wset(w, f, x, lambda_, None)

def gsl_multifit_fdfridge_wset(w, f, x, lambda_, wts):
    n = w.n
    p = w.p
    if n != f.n or p != f.p:
        gsl_error('function size does not match solver', 19)
        return 19
    elif p != x.size:
        gsl_error('vector length does not match solver', 19)
        return 19
    elif wts is not None and n != wts.size:
        gsl_error('weight vector length does not match solver', 19)
        return 19
    else:
        wv = gsl_vector_subvector(w.wts, 0, n)
        w.fdf = f
        w.fdftik.f = fdfridge_f
        w.fdftik.df = fdfridge_df
        w.fdftik.n = n + p
        w.fdftik.p = p
        w.fdftik.params = w
        w.lambda_ = lambda_
        w.L = None
        if wts is not None:
            gsl_vector_memcpy(wv.vector, wts)
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, w.wts)
        else:
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, None)
        f.nevalf = w.fdftik.nevalf
        f.nevaldf = w.fdftik.nevaldf
        return status

def gsl_multifit_fdfridge_set2(w, f, x, lambda_):
    return gsl_multifit_fdfridge_wset2(w, f, x, lambda_, None)

def gsl_multifit_fdfridge_wset2(w, f, x, lambda_, wts):
    n = w.n
    p = w.p
    if n != f.n or p != f.p:
        gsl_error('function size does not match solver', 19)
        return 19
    elif p != x.size:
        gsl_error('vector length does not match solver', 19)
        return 19
    elif lambda_.size != p:
        gsl_error('lambda vector size does not match solver', 19)
        return 19
    elif wts is not None and n != wts.size:
        gsl_error('weight vector length does not match solver', 19)
        return 19
    else:
        wv = gsl_vector_subvector(w.wts, 0, n)
        w.fdf = f
        w.fdf.nevalf = 0
        w.fdf.nevaldf = 0
        w.fdftik.f = fdfridge_f
        w.fdftik.df = fdfridge_df
        w.fdftik.n = n + p
        w.fdftik.p = p
        w.fdftik.params = w
        w.lambda_ = 0.0
        w.L_diag = lambda_
        w.L = None
        if wts is not None:
            gsl_vector_memcpy(wv.vector, wts)
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, w.wts)
        else:
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, None)
        f.nevalf = w.fdftik.nevalf
        f.nevaldf = w.fdftik.nevaldf
        return status

def gsl_multifit_fdfridge_set3(w, f, x, L):
    return gsl_multifit_fdfridge_wset3(w, f, x, L, None)

def gsl_multifit_fdfridge_wset3(w, f, x, L, wts):
    n = w.n
    p = w.p
    if n != f.n or p != f.p:
        gsl_error('function size does not match solver', 19)
        return 19
    elif p != x.size:
        gsl_error('vector length does not match solver', 19)
        return 19
    elif L.size2 != p:
        gsl_error('L matrix size2 does not match solver', 19)
        return 19
    elif wts is not None and n != wts.size:
        gsl_error('weight vector length does not match solver', 19)
        return 19
    else:
        wv = gsl_vector_subvector(w.wts, 0, n)
        w.fdf = f
        w.fdf.nevalf = 0
        w.fdf.nevaldf = 0
        w.fdftik.f = fdfridge_f
        w.fdftik.df = fdfridge_df
        w.fdftik.n = n + p
        w.fdftik.p = p
        w.fdftik.params = w
        w.lambda_ = 0.0
        w.L_diag = None
        w.L = L
        if wts is not None:
            gsl_vector_memcpy(wv.vector, wts)
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, w.wts)
        else:
            status = gsl_multifit_fdfsolver_wset(w.s, w.fdftik, x, None)
        f.nevalf = w.fdftik.nevalf
        f.nevaldf = w.fdftik.nevaldf
        return status

def gsl_multifit_fdfridge_iterate(w):
    status = gsl_multifit_fdfsolver_iterate(w.s)
    w.fdf.nevalf = w.fdftik.nevalf
    w.fdf.nevaldf = w.fdftik.nevaldf
    return status

def gsl_multifit_fdfridge_driver(w, maxiter, xtol, gtol, ftol, info):
    status = gsl_multifit_fdfsolver_driver(w.s, maxiter, xtol, gtol, ftol, info)
    return status

def fdfridge_f(x, params, f):
    w = _ps(params, gsl_multifit_fdfridge)
    n = w.n
    p = w.p
    f_user = gsl_vector_subvector(f, 0, n)
    f_tik = gsl_vector_subvector(f, n, p)
    status = gsl_multifit_eval_wf(w.fdf, x, None, f_user.vector)
    if status:
        return status
    if w.L_diag is not None:
        gsl_vector_memcpy(f_tik.vector, x)
        gsl_vector_mul(f_tik.vector, w.L_diag)
    elif w.L is not None:
        gsl_blas_dgemv(111, 1.0, w.L, x, 0.0, f_tik.vector)
    else:
        gsl_vector_memcpy(f_tik.vector, x)
        gsl_vector_scale(f_tik.vector, w.lambda_)
    return 0

def fdfridge_df(x, params, J):
    w = _ps(params, gsl_multifit_fdfridge)
    n = w.n
    p = w.p
    J_user = gsl_matrix_submatrix(J, 0, 0, n, p)
    J_tik = gsl_matrix_submatrix(J, n, 0, p, p)
    diag = gsl_matrix_diagonal(J_tik.matrix)
    if w.fdf.df is not None:
        status = gsl_multifit_eval_wdf(w.fdf, x, None, J_user.matrix)
    else:
        status = gsl_multifit_eval_wf(w.fdf, x, None, w.f)
        status += gsl_multifit_fdfsolver_dif_df(x, None, w.fdf, w.f, J_user.matrix)
    if status:
        return status
    if w.L_diag is not None:
        gsl_matrix_set_zero(J_tik.matrix)
        gsl_vector_memcpy(diag.vector, w.L_diag)
    elif w.L is not None:
        gsl_matrix_memcpy(J_tik.matrix, w.L)
    else:
        gsl_matrix_set_zero(J_tik.matrix)
        gsl_vector_set_all(diag.vector, w.lambda_)
    return 0
from ..blas.blas import gsl_blas_dgemv
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_diagonal
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.init import gsl_matrix_set_zero
from ..matrix.submatrix import gsl_matrix_submatrix
from ..multifit.fdfsolver import gsl_multifit_eval_wdf, gsl_multifit_eval_wf, gsl_multifit_fdfsolver_alloc, gsl_multifit_fdfsolver_driver, gsl_multifit_fdfsolver_free, gsl_multifit_fdfsolver_iterate, gsl_multifit_fdfsolver_name, gsl_multifit_fdfsolver_position, gsl_multifit_fdfsolver_residual, gsl_multifit_fdfsolver_wset
from ..multifit.fdjac import gsl_multifit_fdfsolver_dif_df
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_all
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul, gsl_vector_scale
from ..vector.subvector import gsl_vector_subvector
