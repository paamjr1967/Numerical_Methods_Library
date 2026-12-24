"""Translated from multifit/work.c of the GNU Scientific Library 2.9.
Copyright (C) 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_multifit_linear_workspace

def gsl_multifit_linear_alloc(nmax, pmax):
    w = gsl_multifit_linear_workspace()
    if w is None:
        gsl_error('failed to allocate space for multifit_linear struct', 8)
        return None
    w.nmax = nmax
    w.pmax = pmax
    w.n = 0
    w.p = 0
    w.rcond = 0.0
    w.A = gsl_matrix_alloc(nmax, pmax)
    if w.A is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for A', 8)
        return None
    w.Q = gsl_matrix_alloc(pmax, pmax)
    if w.Q is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for Q', 8)
        return None
    w.QSI = gsl_matrix_alloc(pmax, pmax)
    if w.QSI is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for QSI', 8)
        return None
    w.S = gsl_vector_alloc(pmax)
    if w.S is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for S', 8)
        return None
    w.t = gsl_vector_alloc(nmax)
    if w.t is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for t', 8)
        return None
    w.xt = gsl_vector_calloc(pmax)
    if w.xt is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for xt', 8)
        return None
    w.D = gsl_vector_calloc(pmax)
    if w.D is None:
        gsl_multifit_linear_free(w)
        gsl_error('failed to allocate space for D', 8)
        return None
    return w

def gsl_multifit_linear_free(w):
    if not w is not None:
        return
    if w.A is not None:
        gsl_matrix_free(w.A)
    if w.Q is not None:
        gsl_matrix_free(w.Q)
    if w.QSI is not None:
        gsl_matrix_free(w.QSI)
    if w.S is not None:
        gsl_vector_free(w.S)
    if w.t is not None:
        gsl_vector_free(w.t)
    if w.xt is not None:
        gsl_vector_free(w.xt)
    if w.D is not None:
        gsl_vector_free(w.D)
from .._err import gsl_error
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..vector.init import gsl_vector_alloc, gsl_vector_calloc, gsl_vector_free
