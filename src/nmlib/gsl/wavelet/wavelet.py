"""Translated from wavelet/wavelet.c of the GNU Scientific Library 2.9.
Copyright (C) 2004, 2009 Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._rt import _Field
from .._types import gsl_wavelet, gsl_wavelet_workspace

def gsl_wavelet_alloc(T, k):
    w = gsl_wavelet()
    if w is None:
        gsl_error('failed to allocate space for wavelet struct', 8)
        return None
    w.type_ = T
    status = T.init((_Field(w, 'h1'), 0), (_Field(w, 'g1'), 0), (_Field(w, 'h2'), 0), (_Field(w, 'g2'), 0), (_Field(w, 'nc'), 0), (_Field(w, 'offset'), 0), k)
    if status:
        gsl_error('invalid wavelet member', 4)
        return None
    return w

def gsl_wavelet_free(w):
    if not w is not None:
        return

def gsl_wavelet_name(w):
    return w.type_.name

def gsl_wavelet_workspace_alloc(n):
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    work = gsl_wavelet_workspace()
    if work is None:
        gsl_error('failed to allocate struct', 8)
        return None
    work.n = n
    work.scratch = ([0.0] * n, 0)
    if work.scratch is None:
        gsl_error('failed to allocate scratch space', 8)
        return None
    return work

def gsl_wavelet_workspace_free(work):
    if not work is not None:
        return
    work.scratch = None
from .._err import gsl_error
