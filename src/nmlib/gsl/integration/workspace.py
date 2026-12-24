"""Translated from integration/workspace.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_integration_workspace

def gsl_integration_workspace_alloc(n):
    if n == 0:
        gsl_error('workspace length n must be positive integer', 1)
        return None
    w = gsl_integration_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace struct', 8)
        return None
    w.alist = ([0.0] * n, 0)
    if w.alist is None:
        gsl_error('failed to allocate space for alist ranges', 8)
        return None
    w.blist = ([0.0] * n, 0)
    if w.blist is None:
        gsl_error('failed to allocate space for blist ranges', 8)
        return None
    w.rlist = ([0.0] * n, 0)
    if w.rlist is None:
        gsl_error('failed to allocate space for rlist ranges', 8)
        return None
    w.elist = ([0.0] * n, 0)
    if w.elist is None:
        gsl_error('failed to allocate space for elist ranges', 8)
        return None
    w.order = ([0] * n, 0)
    if w.order is None:
        gsl_error('failed to allocate space for order ranges', 8)
        return None
    w.level = ([0] * n, 0)
    if w.level is None:
        gsl_error('failed to allocate space for order ranges', 8)
        return None
    w.size = 0
    w.limit = n
    w.maximum_level = 0
    return w

def gsl_integration_workspace_free(w):
    if not w is not None:
        return
from .._err import gsl_error
