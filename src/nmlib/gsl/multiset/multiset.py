"""Translated from multiset/multiset.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 Szymon Jaroszewicz
Copyright (C) 2009 Rhys Ulerich
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_multiset_n(c):
    return c.n

def gsl_multiset_k(c):
    return c.k

def gsl_multiset_data(c):
    return c.data

def gsl_multiset_valid(c):
    n = c.n
    k = c.k
    for i in range(k):
        ci = c.data[0][c.data[1] + i]
        if ci >= n:
            gsl_error('multiset index outside range', -1)
            return -1
        for j in range(i):
            if c.data[0][c.data[1] + j] > ci:
                gsl_error('multiset indices not in increasing order', -1)
                return -1
    return 0

def gsl_multiset_next(c):
    n = c.n
    k = c.k
    data = c.data
    data_b, data_o = data or _N
    if k == 0:
        return -1
    i = k - 1 & 18446744073709551615
    while i > 0 and data_b[data_o + i] == n - 1 & 18446744073709551615:
        i = i - 1 & 18446744073709551615
    if i == 0 and data_b[data_o] == n - 1 & 18446744073709551615:
        return -1
    data_b[data_o + i] += 1
    while i < k - 1 & 18446744073709551615:
        data_b[data_o + (i + 1)] = data_b[data_o + i]
        i += 1
    return 0

def gsl_multiset_prev(c):
    n = c.n
    k = c.k
    data = c.data
    data_b, data_o = data or _N
    if k == 0:
        return -1
    i = k - 1 & 18446744073709551615
    while i > 0 and data_b[data_o + (i - 1)] == data_b[data_o + i]:
        i = i - 1 & 18446744073709551615
    if i == 0 and data_b[data_o + i] == 0:
        return -1
    data_b[data_o + i] = data_b[data_o + i] - 1 & 18446744073709551615
    if data_b[data_o + i] < n - 1 & 18446744073709551615:
        while i < k - 1 & 18446744073709551615:
            data_b[data_o + (i := (i + 1))] = n - 1 & 18446744073709551615
    return 0

def gsl_multiset_memcpy(dest, src):
    src_n = src.n
    src_k = src.k
    dest_n = dest.n
    dest_k = dest.k
    if src_n != dest_n or src_k != dest_k:
        gsl_error('multiset lengths are not equal', 19)
        return 19
    for j in range(src_k):
        dest.data[0][dest.data[1] + j] = src.data[0][src.data[1] + j]
    return 0
from .._err import gsl_error
