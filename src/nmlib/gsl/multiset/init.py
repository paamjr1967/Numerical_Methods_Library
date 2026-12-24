"""Translated from multiset/init.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 Szymon Jaroszewicz
Copyright (C) 2009 Brian Gough
Copyright (C) 2009 Rhys Ulerich
GNU General Public License, version 3 or later.
"""
from .._types import gsl_multiset_struct

def gsl_multiset_alloc(n, k):
    if n == 0:
        gsl_error('multiset parameter n must be positive integer', 1)
        return None
    c = gsl_multiset_struct()
    if c is None:
        gsl_error('failed to allocate space for multiset struct', 8)
        return None
    if k > 0:
        c.data = ([0] * k, 0)
        if c.data is None:
            gsl_error('failed to allocate space for multiset data', 8)
            return None
    else:
        c.data = None
    c.n = n
    c.k = k
    return c

def gsl_multiset_calloc(n, k):
    c = gsl_multiset_alloc(n, k)
    if c is None:
        return None
    for i in range(k):
        c.data[0][c.data[1] + i] = 0
    return c

def gsl_multiset_init_first(c):
    k = c.k
    for i in range(k):
        c.data[0][c.data[1] + i] = 0

def gsl_multiset_init_last(c):
    k = c.k
    n = c.n
    for i in range(k):
        c.data[0][c.data[1] + i] = n - 1 & 18446744073709551615

def gsl_multiset_free(c):
    if not c is not None:
        return
from .._err import gsl_error
