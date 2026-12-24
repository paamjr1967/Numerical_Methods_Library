"""Translated from roots/fdfsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Mem
from .._types import gsl_root_fdfsolver

def gsl_root_fdfsolver_alloc(T):
    s = gsl_root_fdfsolver()
    if s is None:
        gsl_error('failed to allocate space for root solver struct', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_error('failed to allocate space for root solver state', 8)
        return None
    s.type_ = T
    s.fdf = None
    return s

def gsl_root_fdfsolver_set(s, f, root):
    s.fdf = f
    s.root = root
    return s.type_.set_(s.state, s.fdf, (_Field(s, 'root'), 0))

def gsl_root_fdfsolver_iterate(s):
    return s.type_.iterate(s.state, s.fdf, (_Field(s, 'root'), 0))

def gsl_root_fdfsolver_free(s):
    if not s is not None:
        return

def gsl_root_fdfsolver_name(s):
    return s.type_.name

def gsl_root_fdfsolver_root(s):
    return s.root
from .._err import gsl_error
