"""Translated from multilarge_nlinear/fdf.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _sqrt
from .._types import gsl_multilarge_nlinear_parameters, gsl_multilarge_nlinear_workspace

def gsl_multilarge_nlinear_alloc(T, params, n, p):
    if n < p:
        gsl_error('insufficient data points, n < p', 4)
        return None
    w = gsl_multilarge_nlinear_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.n = n
    w.p = p
    w.type_ = T
    w.fdf = None
    w.niter = 0
    w.params._set(params)
    if w.params.trs is gsl_multilarge_nlinear_trs_cgst:
        w.params.solver = gsl_multilarge_nlinear_solver_none
    w.x = gsl_vector_calloc(p)
    if w.x is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for x', 8)
        return None
    w.f = gsl_vector_calloc(n)
    if w.f is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for f', 8)
        return None
    w.dx = gsl_vector_calloc(p)
    if w.dx is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for dx', 8)
        return None
    w.g = gsl_vector_alloc(p)
    if w.g is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for g', 8)
        return None
    if w.params.solver is gsl_multilarge_nlinear_solver_cholesky or w.params.solver is gsl_multilarge_nlinear_solver_mcholesky:
        w.JTJ = gsl_matrix_alloc(p, p)
        if w.JTJ is None:
            gsl_multilarge_nlinear_free(w)
            gsl_error('failed to allocate space for JTJ', 8)
            return None
    w.sqrt_wts_work = gsl_vector_calloc(n)
    if w.sqrt_wts_work is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for weights', 8)
        return None
    w.state = T.alloc(w.params, n, p)
    if w.state is None:
        gsl_multilarge_nlinear_free(w)
        gsl_error('failed to allocate space for state', 8)
        return None
    return w

def gsl_multilarge_nlinear_free(w):
    if not w is not None:
        return
    if w.state is not None:
        w.type_.free(w.state)
    if w.dx is not None:
        gsl_vector_free(w.dx)
    if w.x is not None:
        gsl_vector_free(w.x)
    if w.f is not None:
        gsl_vector_free(w.f)
    if w.sqrt_wts_work is not None:
        gsl_vector_free(w.sqrt_wts_work)
    if w.g is not None:
        gsl_vector_free(w.g)
    if w.JTJ is not None:
        gsl_matrix_free(w.JTJ)

def gsl_multilarge_nlinear_default_parameters():
    params = gsl_multilarge_nlinear_parameters()
    params.trs = gsl_multilarge_nlinear_trs_lm
    params.scale = gsl_multilarge_nlinear_scale_more
    params.solver = gsl_multilarge_nlinear_solver_cholesky
    params.fdtype = 0
    params.factor_up = 3.0
    params.factor_down = 2.0
    params.avmax = 0.75
    params.h_df = 1.4901161193847656e-08
    params.h_fvv = 0.01
    params.max_iter = 0
    params.tol = 1e-06
    return params

def gsl_multilarge_nlinear_init(x, fdf, w):
    return gsl_multilarge_nlinear_winit(x, None, fdf, w)

def gsl_multilarge_nlinear_winit(x, wts, fdf, w):
    n = w.f.size
    if n != fdf.n:
        gsl_error('function size does not match workspace', 19)
        return 19
    elif w.x.size != x.size:
        gsl_error('vector length does not match workspace', 19)
        return 19
    elif wts is not None and n != wts.size:
        gsl_error('weight vector length does not match workspace', 19)
        return 19
    else:
        fdf.nevalf = 0
        fdf.nevaldfu = 0
        fdf.nevaldf2 = 0
        fdf.nevalfvv = 0
        w.fdf = fdf
        gsl_vector_memcpy(w.x, x)
        w.niter = 0
        if wts is not None:
            w.sqrt_wts = w.sqrt_wts_work
            for i in range(n):
                wi = wts.data[0][wts.data[1] + i * wts.stride]
                gsl_vector_set(w.sqrt_wts, i, _sqrt(wi))
        else:
            w.sqrt_wts = None
        return w.type_.init(w.state, w.sqrt_wts, w.fdf, w.x, w.f, w.g, w.JTJ)

def gsl_multilarge_nlinear_iterate(w):
    status = w.type_.iterate(w.state, w.sqrt_wts, w.fdf, w.x, w.f, w.g, w.JTJ, w.dx)
    w.niter += 1
    return status

def gsl_multilarge_nlinear_avratio(w):
    return w.type_.avratio(w.state)

def gsl_multilarge_nlinear_rcond(rcond, w):
    status = w.type_.rcond(rcond, w.JTJ, w.state)
    return status

def gsl_multilarge_nlinear_covar(covar, w):
    if covar.size1 != covar.size2:
        gsl_error('covariance matrix must be square', 20)
        return 20
    elif covar.size1 != w.p:
        gsl_error('covariance matrix does not match workspace', 19)
        return 19
    else:
        status = w.type_.covar(w.JTJ, covar, w.state)
        return status

def gsl_multilarge_nlinear_driver(maxiter, xtol, gtol, ftol, callback, callback_params, info, w):
    iter = 0
    if callback is not None:
        callback(iter, callback_params, w)
    while True:
        status = gsl_multilarge_nlinear_iterate(w)
        if status == 27 and iter == 0:
            info[0][info[1]] = status
            return 11
        iter += 1
        if callback is not None:
            callback(iter, callback_params, w)
        status = gsl_multilarge_nlinear_test(xtol, gtol, ftol, info, w)
        if not (status == -2 and iter < maxiter):
            break
    if (status == 29 or status == 30) or status == 31:
        info[0][info[1]] = status
        status = 0
    if iter >= maxiter and status != 0:
        status = 11
    return status

def gsl_multilarge_nlinear_name(w):
    return w.type_.name

def gsl_multilarge_nlinear_position(w):
    return w.x

def gsl_multilarge_nlinear_residual(w):
    return w.f

def gsl_multilarge_nlinear_step(w):
    return w.dx

def gsl_multilarge_nlinear_niter(w):
    return w.niter

def gsl_multilarge_nlinear_trs_name(w):
    return w.params.trs.name

def gsl_multilarge_nlinear_eval_f(fdf, x, swts, y):
    s = fdf.f(x, fdf.params, y)
    fdf.nevalf += 1
    if swts is not None:
        gsl_vector_mul(y, swts)
    return s

def gsl_multilarge_nlinear_eval_df(TransJ, x, f, u, swts, h, fdtype, fdf, v, JTJ, work):
    n = fdf.n
    p = fdf.p
    if u is not None and (TransJ == 111 and u.size != p or (TransJ == 112 and u.size != n)):
        gsl_error('u vector has wrong size', 19)
        return 19
    elif v is not None and (TransJ == 111 and v.size != n or (TransJ == 112 and v.size != p)):
        gsl_error('v vector has wrong size', 19)
        return 19
    elif JTJ is not None and (JTJ.size1 != p or JTJ.size2 != p):
        gsl_error('JTJ matrix has wrong size', 19)
        return 19
    else:
        status = 0
        if fdf.df is not None:
            status = fdf.df(TransJ, x, u, fdf.params, v, JTJ)
            if v is not None:
                fdf.nevaldfu += 1
            if JTJ is not None:
                fdf.nevaldf2 += 1
        return status

def gsl_multilarge_nlinear_eval_fvv(h, x, v, f, swts, fdf, yvv, work):
    status = 0
    if fdf.fvv is not None:
        status = fdf.fvv(x, v, fdf.params, yvv)
        fdf.nevalfvv += 1
    if swts is not None:
        gsl_vector_mul(yvv, swts)
    return status
from .._err import gsl_error
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..multilarge_nlinear.scaling import gsl_multilarge_nlinear_scale_more
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..multilarge_nlinear.mcholesky import gsl_multilarge_nlinear_solver_mcholesky
from ..multilarge_nlinear.dummy import gsl_multilarge_nlinear_solver_none
from ..multilarge_nlinear.convergence import gsl_multilarge_nlinear_test
from ..multilarge_nlinear.cgst import gsl_multilarge_nlinear_trs_cgst
from ..multilarge_nlinear.lm import gsl_multilarge_nlinear_trs_lm
from ..vector.init import gsl_vector_alloc, gsl_vector_calloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul
