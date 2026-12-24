"""Translated from combination/combination.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 Szymon Jaroszewicz
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _binc

def gsl_combination_n(c):
    return c.n

def gsl_combination_k(c):
    return c.k

def gsl_combination_data(c):
    return c.data

def gsl_combination_valid(c):
    n = c.n
    k = c.k
    if k > n:
        gsl_error('combination has k greater than n', -1)
        return -1
    for i in range(k):
        ci = c.data[0][c.data[1] + i]
        if ci >= n:
            gsl_error('combination index outside range', -1)
            return -1
        for j in range(i):
            if c.data[0][c.data[1] + j] == ci:
                gsl_error('duplicate combination index', -1)
                return -1
            if c.data[0][c.data[1] + j] > ci:
                gsl_error('combination indices not in increasing order', -1)
                return -1
    return 0

def gsl_combination_next(c):
    n = c.n
    k = c.k
    data = c.data
    data_b, data_o = data or _N
    if k == 0:
        return -1
    i = k - 1 & 18446744073709551615
    while i > 0 and data_b[data_o + i] == n - k + i & 18446744073709551615:
        i = i - 1 & 18446744073709551615
    if i == 0 and data_b[data_o + i] == n - k & 18446744073709551615:
        return -1
    data_b[data_o + i] += 1
    while i < k - 1 & 18446744073709551615:
        data_b[data_o + (i + 1)] = data_b[data_o + i] + 1
        i += 1
    return 0

def gsl_combination_prev(c):
    n = c.n
    k = c.k
    data = c.data
    data_b, data_o = data or _N
    if k == 0:
        return -1
    i = k - 1 & 18446744073709551615
    while i > 0 and data_b[data_o + i] == data_b[data_o + (i - 1)] + 1:
        i = i - 1 & 18446744073709551615
    if i == 0 and data_b[data_o + i] == 0:
        return -1
    _binc(data_b, data_o + ((i := (i + 1)) - 1), -1, 1)
    while i < k:
        data_b[data_o + i] = n - k + i & 18446744073709551615
        i += 1
    return 0

def gsl_combination_memcpy(dest, src):
    src_n = src.n
    src_k = src.k
    dest_n = dest.n
    dest_k = dest.k
    if src_n != dest_n or src_k != dest_k:
        gsl_error('combination lengths are not equal', 19)
        return 19
    for j in range(src_k):
        dest.data[0][dest.data[1] + j] = src.data[0][src.data[1] + j]
    return 0
from .._err import gsl_error
