"""Translated from combination/init.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 Szymon Jaroszewicz
Copyright (C) 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_combination_struct

def gsl_combination_alloc(n, k):
    if n == 0:
        gsl_error('combination parameter n must be positive integer', 1)
        return None
    if k > n:
        gsl_error('combination length k must be an integer less than or equal to n', 1)
        return None
    c = gsl_combination_struct()
    if c is None:
        gsl_error('failed to allocate space for combination struct', 8)
        return None
    if k > 0:
        c.data = ([0] * k, 0)
        if c.data is None:
            gsl_error('failed to allocate space for combination data', 8)
            return None
    else:
        c.data = None
    c.n = n
    c.k = k
    return c

def gsl_combination_calloc(n, k):
    c = gsl_combination_alloc(n, k)
    if c is None:
        return None
    for i in range(k):
        c.data[0][c.data[1] + i] = i
    return c

def gsl_combination_init_first(c):
    k = c.k
    for i in range(k):
        c.data[0][c.data[1] + i] = i

def gsl_combination_init_last(c):
    k = c.k
    n = c.n
    for i in range(k):
        c.data[0][c.data[1] + i] = n - k + i & 18446744073709551615

def gsl_combination_free(c):
    if not c is not None:
        return
from .._err import gsl_error
