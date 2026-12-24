"""Translated from multiroots/fdjac.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_multiroot_fdjacobian(F, x, f, epsrel, jacobian):
    n = x.size
    m = f.size
    n1 = jacobian.size1
    n2 = jacobian.size2
    status = 0
    if m != n1 or n != n2:
        gsl_error('function and jacobian are not conformant', 19)
        return 19
    x1 = gsl_vector_alloc(n)
    if x1 is None:
        gsl_error('failed to allocate space for x1 workspace', 8)
        return 8
    f1 = gsl_vector_alloc(m)
    if f1 is None:
        gsl_vector_free(x1)
        gsl_error('failed to allocate space for f1 workspace', 8)
        return 8
    gsl_vector_memcpy(x1, x)
    for j in range(n):
        xj = x.data[0][x.data[1] + j * x.stride]
        dx = epsrel * abs(xj)
        if dx == 0.0:
            dx = epsrel
        gsl_vector_set(x1, j, xj + dx)
        f_stat = F.f(x1, F.params, f1)
        if f_stat != 0:
            status = 9
            break
        gsl_vector_set(x1, j, xj)
        for i in range(m):
            g1 = f1.data[0][f1.data[1] + i * f1.stride]
            g0 = f.data[0][f.data[1] + i * f.stride]
            gsl_matrix_set(jacobian, i, j, (g1 - g0) / dx if dx else _fdiv(g1 - g0, dx))
        col = gsl_matrix_column(jacobian, j)
        null_col = gsl_vector_isnull(col.vector)
        if null_col:
            status = 21
    gsl_vector_free(x1)
    gsl_vector_free(f1)
    if status:
        return status
    else:
        return 0
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.matrix import gsl_matrix_set
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.prop import gsl_vector_isnull
from ..vector.copy import gsl_vector_memcpy
