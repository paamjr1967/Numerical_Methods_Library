"""Translated from splinalg/itersolve.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_splinalg_itersolve

def gsl_splinalg_itersolve_alloc(T, n, m):
    w = gsl_splinalg_itersolve()
    if w is None:
        gsl_error('failed to allocate space for itersolve struct', 8)
        return None
    w.type_ = T
    w.normr = 0.0
    w.state = w.type_.alloc(n, m)
    if w.state is None:
        gsl_splinalg_itersolve_free(w)
        gsl_error('failed to allocate space for itersolve state', 8)
        return None
    return w

def gsl_splinalg_itersolve_free(w):
    if not w is not None:
        return
    if w.state is not None:
        w.type_.free(w.state)

def gsl_splinalg_itersolve_name(w):
    return w.type_.name

def gsl_splinalg_itersolve_iterate(A, b, tol, x, w):
    status = w.type_.iterate(A, b, tol, x, w.state)
    w.normr = w.type_.normr(w.state)
    return status

def gsl_splinalg_itersolve_normr(w):
    return w.normr
from .._err import gsl_error
