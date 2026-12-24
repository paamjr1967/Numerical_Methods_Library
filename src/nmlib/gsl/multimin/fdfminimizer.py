"""Translated from multimin/fdfminimizer.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Fabrice Rossi
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Mem
from .._types import gsl_multimin_fdfminimizer

def gsl_multimin_fdfminimizer_alloc(T, n):
    s = gsl_multimin_fdfminimizer()
    if s is None:
        gsl_error('failed to allocate space for minimizer struct', 8)
        return None
    s.type_ = T
    s.x = gsl_vector_calloc(n)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.gradient = gsl_vector_calloc(n)
    if s.gradient is None:
        gsl_vector_free(s.x)
        gsl_error('failed to allocate space for gradient', 8)
        return None
    s.dx = gsl_vector_calloc(n)
    if s.dx is None:
        gsl_vector_free(s.x)
        gsl_vector_free(s.gradient)
        gsl_error('failed to allocate space for dx', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_vector_free(s.x)
        gsl_vector_free(s.gradient)
        gsl_vector_free(s.dx)
        gsl_error('failed to allocate space for minimizer state', 8)
        return None
    status = T.alloc(s.state, n)
    if status != 0:
        gsl_vector_free(s.x)
        gsl_vector_free(s.gradient)
        gsl_vector_free(s.dx)
        gsl_error('failed to initialize minimizer state', 8)
        return None
    return s

def gsl_multimin_fdfminimizer_set(s, fdf, x, step_size, tol):
    if s.x.size != fdf.n:
        gsl_error('function incompatible with solver size', 19)
        return 19
    if x.size != fdf.n:
        gsl_error('vector length not compatible with function', 19)
        return 19
    s.fdf = fdf
    gsl_vector_memcpy(s.x, x)
    gsl_vector_set_zero(s.dx)
    return s.type_.set_(s.state, s.fdf, s.x, (_Field(s, 'f'), 0), s.gradient, step_size, tol)

def gsl_multimin_fdfminimizer_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)
    gsl_vector_free(s.dx)
    gsl_vector_free(s.gradient)
    gsl_vector_free(s.x)

def gsl_multimin_fdfminimizer_iterate(s):
    return s.type_.iterate(s.state, s.fdf, s.x, (_Field(s, 'f'), 0), s.gradient, s.dx)

def gsl_multimin_fdfminimizer_restart(s):
    return s.type_.restart(s.state)

def gsl_multimin_fdfminimizer_name(s):
    return s.type_.name

def gsl_multimin_fdfminimizer_x(s):
    return s.x

def gsl_multimin_fdfminimizer_dx(s):
    return s.dx

def gsl_multimin_fdfminimizer_gradient(s):
    return s.gradient

def gsl_multimin_fdfminimizer_minimum(s):
    return s.f
from .._err import gsl_error
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.copy import gsl_vector_memcpy
