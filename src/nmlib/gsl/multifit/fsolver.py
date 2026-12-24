"""Translated from multifit/fsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem
from .._types import gsl_multifit_fsolver

def gsl_multifit_fsolver_alloc(T, n, p):
    if n < p:
        gsl_error('insufficient data points, n < p', 4)
        return None
    s = gsl_multifit_fsolver()
    if s is None:
        gsl_error('failed to allocate space for multifit solver struct', 8)
        return None
    s.x = gsl_vector_calloc(p)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.f = gsl_vector_calloc(n)
    if s.f is None:
        gsl_vector_free(s.x)
        gsl_error('failed to allocate space for f', 8)
        return None
    s.dx = gsl_vector_calloc(p)
    if s.dx is None:
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_error('failed to allocate space for dx', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_vector_free(s.dx)
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_error('failed to allocate space for multifit solver state', 8)
        return None
    s.type_ = T
    status = s.type_.alloc(s.state, n, p)
    if status != 0:
        s.type_.free(s.state)
        gsl_vector_free(s.dx)
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_error('failed to set solver', status)
        return None
    s.function = None
    return s

def gsl_multifit_fsolver_set(s, f, x):
    if s.f.size != f.n:
        gsl_error('function size does not match solver', 19)
        return 19
    if s.x.size != x.size:
        gsl_error('vector length does not match solver', 19)
        return 19
    s.function = f
    gsl_vector_memcpy(s.x, x)
    return s.type_.set_(s.state, s.function, s.x, s.f, s.dx)

def gsl_multifit_fsolver_iterate(s):
    return s.type_.iterate(s.state, s.function, s.x, s.f, s.dx)

def gsl_multifit_fsolver_driver(s, maxiter, epsabs, epsrel):
    iter = 0
    while True:
        status = gsl_multifit_fsolver_iterate(s)
        if status:
            break
        status = gsl_multifit_test_delta(s.dx, s.x, epsabs, epsrel)
        if not (status == -2 and (iter := (iter + 1)) < maxiter):
            break
    return status

def gsl_multifit_fsolver_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)
    gsl_vector_free(s.dx)
    gsl_vector_free(s.x)
    gsl_vector_free(s.f)

def gsl_multifit_fsolver_name(s):
    return s.type_.name

def gsl_multifit_fsolver_position(s):
    return s.x
from .._err import gsl_error
from ..multifit.convergence import gsl_multifit_test_delta
from ..vector.init import gsl_vector_calloc, gsl_vector_free
from ..vector.copy import gsl_vector_memcpy
