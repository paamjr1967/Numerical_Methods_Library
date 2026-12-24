"""Translated from multifit/fdfsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _sqrt
from .._types import gsl_multifit_fdfsolver

def gsl_multifit_fdfsolver_alloc(T, n, p):
    if n < p:
        gsl_error('insufficient data points, n < p', 4)
        return None
    s = gsl_multifit_fdfsolver()
    if s is None:
        gsl_error('failed to allocate space for multifit solver struct', 8)
        return None
    s.x = gsl_vector_calloc(p)
    if s.x is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for x', 8)
        return None
    s.f = gsl_vector_calloc(n)
    if s.f is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for f', 8)
        return None
    s.dx = gsl_vector_calloc(p)
    if s.dx is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for dx', 8)
        return None
    s.g = gsl_vector_alloc(p)
    if s.g is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for g', 8)
        return None
    s.sqrt_wts = gsl_vector_calloc(n)
    if s.sqrt_wts is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for sqrt_wts', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to allocate space for multifit solver state', 8)
        return None
    s.type_ = T
    status = s.type_.alloc(s.state, n, p)
    if status != 0:
        gsl_multifit_fdfsolver_free(s)
        gsl_error('failed to set solver', status)
        return None
    s.fdf = None
    s.niter = 0
    return s

def gsl_multifit_fdfsolver_set(s, f, x):
    return gsl_multifit_fdfsolver_wset(s, f, x, None)

def gsl_multifit_fdfsolver_wset(s, f, x, wts):
    n = s.f.size
    if n != f.n:
        gsl_error('function size does not match solver', 19)
        return 19
    elif s.x.size != x.size:
        gsl_error('vector length does not match solver', 19)
        return 19
    elif wts is not None and n != wts.size:
        gsl_error('weight vector length does not match solver', 19)
        return 19
    else:
        s.fdf = f
        gsl_vector_memcpy(s.x, x)
        s.niter = 0
        if wts is not None:
            for i in range(n):
                wi = wts.data[0][wts.data[1] + i * wts.stride]
                gsl_vector_set(s.sqrt_wts, i, _sqrt(wi))
        else:
            gsl_vector_set_all(s.sqrt_wts, 1.0)
        return s.type_.set_(s.state, s.sqrt_wts, s.fdf, s.x, s.f, s.dx)

def gsl_multifit_fdfsolver_iterate(s):
    status = s.type_.iterate(s.state, s.sqrt_wts, s.fdf, s.x, s.f, s.dx)
    s.niter += 1
    return status

def gsl_multifit_fdfsolver_driver(s, maxiter, xtol, gtol, ftol, info):
    iter = 0
    while True:
        status = gsl_multifit_fdfsolver_iterate(s)
        if status != 0 and status != 27:
            break
        status = gsl_multifit_fdfsolver_test(s, xtol, gtol, ftol, info)
        if not (status == -2 and (iter := (iter + 1)) < maxiter):
            break
    if (status == 29 or status == 30) or status == 31:
        info[0][info[1]] = status
        status = 0
    if iter >= maxiter and status != 0:
        status = 11
    return status

def gsl_multifit_fdfsolver_jac(s, J):
    n = s.f.size
    p = s.x.size
    if n != J.size1 or p != J.size2:
        gsl_error('Jacobian dimensions do not match solver', 19)
        return 19
    else:
        return s.type_.jac(s.state, J)

def gsl_multifit_fdfsolver_free(s):
    if not s is not None:
        return
    if s.state is not None:
        s.type_.free(s.state)
    if s.dx is not None:
        gsl_vector_free(s.dx)
    if s.x is not None:
        gsl_vector_free(s.x)
    if s.f is not None:
        gsl_vector_free(s.f)
    if s.sqrt_wts is not None:
        gsl_vector_free(s.sqrt_wts)
    if s.g is not None:
        gsl_vector_free(s.g)

def gsl_multifit_fdfsolver_name(s):
    return s.type_.name

def gsl_multifit_fdfsolver_position(s):
    return s.x

def gsl_multifit_fdfsolver_residual(s):
    return s.f

def gsl_multifit_fdfsolver_niter(s):
    return s.niter

def gsl_multifit_eval_wf(fdf, x, swts, y):
    s = fdf.f(x, fdf.params, y)
    fdf.nevalf += 1
    if swts is not None:
        gsl_vector_mul(y, swts)
    return s

def gsl_multifit_eval_wdf(fdf, x, swts, dy):
    status = fdf.df(x, fdf.params, dy)
    fdf.nevaldf += 1
    if swts is not None:
        n = swts.size
        for i in range(n):
            swi = swts.data[0][swts.data[1] + i * swts.stride]
            v = gsl_matrix_row(dy, i)
            gsl_vector_scale(v.vector, swi)
    return status
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_row
from ..multifit.convergence import gsl_multifit_fdfsolver_test
from ..vector.init import gsl_vector_alloc, gsl_vector_calloc, gsl_vector_free, gsl_vector_set_all
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_mul, gsl_vector_scale
