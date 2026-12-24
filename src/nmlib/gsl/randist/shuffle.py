"""Translated from randist/shuffle.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""

def swap(base, size, i, j):
    c = size // 8
    if i != j:
        b, o = base
        i = o + i * c
        j = o + j * c
        b[i:i + c], b[j:j + c] = (b[j:j + c], b[i:i + c])

def copy(dest, i, src, j, size):
    c = size // 8
    dest[0][dest[1] + i * c:dest[1] + i * c + c] = src[0][src[1] + j * c:src[1] + j * c + c]

def gsl_ran_shuffle(r, base, n, size):
    size = size + 7 & -8
    for i in range(n - 1 & 18446744073709551615, 0, -1):
        j = gsl_rng_uniform_int(r, i + 1)
        swap(base, size, i, j)

def gsl_ran_choose(r, dest, k, src, n, size):
    size = size + 7 & -8
    j = 0
    if k > n:
        gsl_error('k is greater than n, cannot sample more than n items', 4)
        return 4
    i = 0
    while i < n and j < k:
        if (n - i & 18446744073709551615) * gsl_rng_uniform(r) < k - j & 18446744073709551615:
            copy(dest, j, src, i, size)
            j += 1
        i += 1
    return 0

def gsl_ran_sample(r, dest, k, src, n, size):
    size = size + 7 & -8
    j = 0
    for i in range(k):
        j = gsl_rng_uniform_int(r, n)
        copy(dest, i, src, j, size)
from .._err import gsl_error
from ..rng.inline import gsl_rng_uniform, gsl_rng_uniform_int
