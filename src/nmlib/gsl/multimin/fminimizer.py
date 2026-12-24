"""Translated from multimin/fminimizer.c of the GNU Scientific Library 2.9.
Copyright (C) 2002, 2009 Tuomo Keskitalo, Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Mem
from .._types import gsl_multimin_fminimizer

def gsl_multimin_fminimizer_alloc(T, n):
    s = gsl_multimin_fminimizer()
    if s is None:
        gsl_error('failed to allocate space for minimizer struct', 8)
        return None
    s.type_ = T
    s.x = gsl_vector_calloc(n)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_vector_free(s.x)
        gsl_error('failed to allocate space for minimizer state', 8)
        return None
    status = T.alloc(s.state, n)
    if status != 0:
        gsl_vector_free(s.x)
        gsl_error('failed to initialize minimizer state', 8)
        return None
    return s

def gsl_multimin_fminimizer_set(s, f, x, step_size):
    if s.x.size != f.n:
        gsl_error('function incompatible with solver size', 19)
        return 19
    if x.size != f.n or step_size.size != f.n:
        gsl_error('vector length not compatible with function', 19)
        return 19
    s.f = f
    gsl_vector_memcpy(s.x, x)
    return s.type_.set_(s.state, s.f, s.x, (_Field(s, 'size'), 0), step_size)

def gsl_multimin_fminimizer_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)
    gsl_vector_free(s.x)

def gsl_multimin_fminimizer_iterate(s):
    return s.type_.iterate(s.state, s.f, s.x, (_Field(s, 'size'), 0), (_Field(s, 'fval'), 0))

def gsl_multimin_fminimizer_name(s):
    return s.type_.name

def gsl_multimin_fminimizer_x(s):
    return s.x

def gsl_multimin_fminimizer_minimum(s):
    return s.fval

def gsl_multimin_fminimizer_size(s):
    return s.size
from .._err import gsl_error
from ..vector.init import gsl_vector_calloc, gsl_vector_free
from ..vector.copy import gsl_vector_memcpy
