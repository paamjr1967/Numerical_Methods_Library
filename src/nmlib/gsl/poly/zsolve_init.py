"""Translated from poly/zsolve_init.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_poly_complex_workspace

def gsl_poly_complex_workspace_alloc(n):
    if n == 0:
        gsl_error('matrix size n must be positive integer', 1)
        return None
    w = gsl_poly_complex_workspace()
    if w is None:
        gsl_error('failed to allocate space for struct', 8)
        return None
    nc = n - 1 & 18446744073709551615
    w.nc = nc
    w.matrix = ([0.0] * (nc * nc), 0)
    if w.matrix is None:
        gsl_error('failed to allocate space for workspace matrix', 8)
        return None
    return w

def gsl_poly_complex_workspace_free(w):
    if not w is not None:
        return
from .._err import gsl_error
