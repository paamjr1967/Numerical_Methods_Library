"""Translated from multimin/diff.c of the GNU Scientific Library 2.9.
Copyright (C) 2000 David Morrison
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_multimin_diff(f, x, g):
    n = f.n
    h = 1.4901161193847656e-08
    x1 = gsl_vector_alloc(n)
    gsl_vector_memcpy(x1, x)
    for i in range(n):
        xi = x.data[0][x.data[1] + i * x.stride]
        dx = abs(xi) * h
        if dx == 0.0:
            dx = h
        gsl_vector_set(x1, i, xi + dx)
        fh = f.f(x1, f.params)
        gsl_vector_set(x1, i, xi - dx)
        fl = f.f(x1, f.params)
        gsl_vector_set(x1, i, xi)
        gsl_vector_set(g, i, _fdiv(fh - fl, 2.0 * dx))
    gsl_vector_free(x1)
    return 0
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
