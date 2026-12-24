"""Translated from multifit_nlinear/fdf.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _sqrt
from .._types import gsl_multifit_nlinear_parameters, gsl_multifit_nlinear_workspace

def gsl_multifit_nlinear_alloc(T, params, n, p):
    if n < p:
        gsl_error('insufficient data points, n < p', 4)
        return None
    w = gsl_multifit_nlinear_workspace()
    if w is None:
        gsl_error('failed to allocate space for multifit workspace', 8)
        return None
    w.x = gsl_vector_calloc(p)
    if w.x is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for x', 8)
        return None
    w.f = gsl_vector_calloc(n)
    if w.f is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for f', 8)
        return None
    w.dx = gsl_vector_calloc(p)
    if w.dx is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for dx', 8)
        return None
    w.g = gsl_vector_alloc(p)
    if w.g is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for g', 8)
        return None
    w.J = gsl_matrix_alloc(n, p)
    if w.J is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for Jacobian', 8)
        return None
    w.sqrt_wts_work = gsl_vector_calloc(n)
    if w.sqrt_wts_work is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for weights', 8)
        return None
    w.state = T.alloc(params, n, p)
    if w.state is None:
        gsl_multifit_nlinear_free(w)
        gsl_error('failed to allocate space for multifit state', 8)
        return None
    w.type_ = T
    w.fdf = None
    w.niter = 0
    w.params._set(params)
    return w

def gsl_multifit_nlinear_free(w):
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
    if w.J is not None:
        gsl_matrix_free(w.J)

def gsl_multifit_nlinear_default_parameters():
    params = gsl_multifit_nlinear_parameters()
    params.trs = gsl_multifit_nlinear_trs_lm
    params.scale = gsl_multifit_nlinear_scale_more
    params.solver = gsl_multifit_nlinear_solver_qr
    params.fdtype = 0
    params.factor_up = 3.0
    params.factor_down = 2.0
    params.avmax = 0.75
    params.h_df = 1.4901161193847656e-08
    params.h_fvv = 0.02
    return params

def gsl_multifit_nlinear_init(x, fdf, w):
    return gsl_multifit_nlinear_winit(x, None, fdf, w)

def gsl_multifit_nlinear_winit(x, wts, fdf, w):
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
        fdf.nevaldf = 0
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
        return w.type_.init(w.state, w.sqrt_wts, w.fdf, w.x, w.f, w.J, w.g)

def gsl_multifit_nlinear_iterate(w):
    status = w.type_.iterate(w.state, w.sqrt_wts, w.fdf, w.x, w.f, w.J, w.g, w.dx)
    w.niter += 1
    return status

def gsl_multifit_nlinear_avratio(w):
    return w.type_.avratio(w.state)

def gsl_multifit_nlinear_driver(maxiter, xtol, gtol, ftol, callback, callback_params, info, w):
    iter = 0
    if callback is not None:
        callback(iter, callback_params, w)
    while True:
        status = gsl_multifit_nlinear_iterate(w)
        if status == 27 and iter == 0:
            info[0][info[1]] = status
            return 11
        iter += 1
        if callback is not None:
            callback(iter, callback_params, w)
        status = gsl_multifit_nlinear_test(xtol, gtol, ftol, info, w)
        if not (status == -2 and iter < maxiter):
            break
    if (status == 29 or status == 30) or status == 31:
        info[0][info[1]] = status
        status = 0
    if iter >= maxiter and status != 0:
        status = 11
    return status

def gsl_multifit_nlinear_jac(w):
    return w.J

def gsl_multifit_nlinear_name(w):
    return w.type_.name

def gsl_multifit_nlinear_position(w):
    return w.x

def gsl_multifit_nlinear_residual(w):
    return w.f

def gsl_multifit_nlinear_niter(w):
    return w.niter

def gsl_multifit_nlinear_rcond(rcond, w):
    status = w.type_.rcond(rcond, w.state)
    return status

def gsl_multifit_nlinear_trs_name(w):
    return w.params.trs.name

def gsl_multifit_nlinear_eval_f(fdf, x, swts, y):
    s = fdf.f(x, fdf.params, y)
    fdf.nevalf += 1
    if swts is not None:
        gsl_vector_mul(y, swts)
    return s

def gsl_multifit_nlinear_eval_df(x, f, swts, h, fdtype, fdf, df, work):
    if fdf.df is not None:
        status = fdf.df(x, fdf.params, df)
        fdf.nevaldf += 1
        if swts is not None:
            n = swts.size
            for i in range(n):
                swi = swts.data[0][swts.data[1] + i * swts.stride]
                v = gsl_matrix_row(df, i)
                gsl_vector_scale(v.vector, swi)
    else:
        status = gsl_multifit_nlinear_df(h, fdtype, x, swts, fdf, f, df, work)
    return status

def gsl_multifit_nlinear_eval_fvv(h, x, v, f, J, swts, fdf, yvv, work):
    if fdf.fvv is not None:
        status = fdf.fvv(x, v, fdf.params, yvv)
        fdf.nevalfvv += 1
        if swts is not None:
            gsl_vector_mul(yvv, swts)
    else:
        status = gsl_multifit_nlinear_fdfvv(h, x, v, f, J, swts, fdf, yvv, work)
    return status
from .._err import gsl_error
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.rowcol import gsl_matrix_row
from ..multifit_nlinear.fdjac import gsl_multifit_nlinear_df
from ..multifit_nlinear.fdfvv import gsl_multifit_nlinear_fdfvv
from ..multifit_nlinear.scaling import gsl_multifit_nlinear_scale_more
from ..multifit_nlinear.qr import gsl_multifit_nlinear_solver_qr
from ..multifit_nlinear.convergence import gsl_multifit_nlinear_test
from ..multifit_nlinear.lm import gsl_multifit_nlinear_trs_lm
from ..vector.init import gsl_vector_alloc, gsl_vector_calloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul, gsl_vector_scale
