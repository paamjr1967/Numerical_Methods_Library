"""Translated from multiroots/fdfsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem
from .._types import gsl_multiroot_fdfsolver

def gsl_multiroot_fdfsolver_alloc(T, n):
    s = gsl_multiroot_fdfsolver()
    if s is None:
        gsl_error('failed to allocate space for multiroot solver struct', 8)
        return None
    s.x = gsl_vector_calloc(n)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.f = gsl_vector_calloc(n)
    if s.f is None:
        gsl_vector_free(s.x)
        gsl_error('failed to allocate space for f', 8)
        return None
    s.J = gsl_matrix_calloc(n, n)
    if s.J is None:
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_error('failed to allocate space for g', 8)
        return None
    s.dx = gsl_vector_calloc(n)
    if s.dx is None:
        gsl_matrix_free(s.J)
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_error('failed to allocate space for dx', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_vector_free(s.dx)
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_matrix_free(s.J)
        gsl_error('failed to allocate space for multiroot solver state', 8)
        return None
    s.type_ = T
    status = s.type_.alloc(s.state, n)
    if status != 0:
        gsl_vector_free(s.dx)
        gsl_vector_free(s.x)
        gsl_vector_free(s.f)
        gsl_matrix_free(s.J)
        gsl_error('failed to set solver', status)
        return None
    s.fdf = None
    return s

def gsl_multiroot_fdfsolver_set(s, f, x):
    if s.x.size != f.n:
        gsl_error('function incompatible with solver size', 19)
        return 19
    if x.size != f.n:
        gsl_error('vector length not compatible with function', 19)
        return 19
    s.fdf = f
    gsl_vector_memcpy(s.x, x)
    return s.type_.set_(s.state, s.fdf, s.x, s.f, s.J, s.dx)

def gsl_multiroot_fdfsolver_iterate(s):
    return s.type_.iterate(s.state, s.fdf, s.x, s.f, s.J, s.dx)

def gsl_multiroot_fdfsolver_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)
    gsl_vector_free(s.dx)
    gsl_vector_free(s.x)
    gsl_vector_free(s.f)
    gsl_matrix_free(s.J)

def gsl_multiroot_fdfsolver_name(s):
    return s.type_.name

def gsl_multiroot_fdfsolver_root(s):
    return s.x

def gsl_multiroot_fdfsolver_dx(s):
    return s.dx

def gsl_multiroot_fdfsolver_f(s):
    return s.f
from .._err import gsl_error
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..vector.init import gsl_vector_calloc, gsl_vector_free
from ..vector.copy import gsl_vector_memcpy
