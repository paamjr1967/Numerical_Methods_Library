"""Translated from permutation/init.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_permutation_struct

def gsl_permutation_alloc(n):
    if n == 0:
        gsl_error('permutation length n must be positive integer', 1)
        return None
    p = gsl_permutation_struct()
    if p is None:
        gsl_error('failed to allocate space for permutation struct', 8)
        return None
    p.data = ([0] * n, 0)
    if p.data is None:
        gsl_error('failed to allocate space for permutation data', 8)
        return None
    p.size = n
    return p

def gsl_permutation_calloc(n):
    p = gsl_permutation_alloc(n)
    if p is None:
        return None
    for i in range(n):
        p.data[0][p.data[1] + i] = i
    return p

def gsl_permutation_init(p):
    n = p.size
    for i in range(n):
        p.data[0][p.data[1] + i] = i

def gsl_permutation_free(p):
    if not p is not None:
        return
from .._err import gsl_error
