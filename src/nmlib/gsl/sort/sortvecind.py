"""Translated from sort/sortvecind.c of the GNU Scientific Library 2.9.
Copyright (C) 1999  Thomas Walter
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def index_downheap(p, data, stride, N, k):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    pki = p_b[p_o + k]
    while k <= N // 2:
        j = 2 * k
        if j < N and data_b[data_o + p_b[p_o + j] * stride] < data_b[data_o + p_b[p_o + (j + 1)] * stride]:
            j += 1
        if not data_b[data_o + pki * stride] < data_b[data_o + p_b[p_o + j] * stride]:
            break
        p_b[p_o + k] = p_b[p_o + j]
        k = j
    p_b[p_o + k] = pki

def gsl_sort_index(p, data, stride, n):
    p_b, p_o = p or _N
    if n == 0:
        return
    for i in range(n):
        p_b[p_o + i] = i
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        index_downheap(p, data, stride, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = p_b[p_o]
        p_b[p_o] = p_b[p_o + N]
        p_b[p_o + N] = tmp
        N = N - 1 & 18446744073709551615
        index_downheap(p, data, stride, N, 0)

def gsl_sort_vector_index(permutation, v):
    if permutation.size != v.size:
        gsl_error('permutation and vector lengths are not equal', 19)
        return 19
    gsl_sort_index(permutation.data, v.data, v.stride, v.size)
    return 0

def index_int_downheap(p, data, stride, N, k):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    pki = p_b[p_o + k]
    while k <= N // 2:
        j = 2 * k
        if j < N and data_b[data_o + p_b[p_o + j] * stride] < data_b[data_o + p_b[p_o + (j + 1)] * stride]:
            j += 1
        if not data_b[data_o + pki * stride] < data_b[data_o + p_b[p_o + j] * stride]:
            break
        p_b[p_o + k] = p_b[p_o + j]
        k = j
    p_b[p_o + k] = pki

def gsl_sort_int_index(p, data, stride, n):
    p_b, p_o = p or _N
    if n == 0:
        return
    for i in range(n):
        p_b[p_o + i] = i
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        index_int_downheap(p, data, stride, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = p_b[p_o]
        p_b[p_o] = p_b[p_o + N]
        p_b[p_o + N] = tmp
        N = N - 1 & 18446744073709551615
        index_int_downheap(p, data, stride, N, 0)

def gsl_sort_vector_int_index(permutation, v):
    if permutation.size != v.size:
        gsl_error('permutation and vector lengths are not equal', 19)
        return 19
    gsl_sort_int_index(permutation.data, v.data, v.stride, v.size)
    return 0
from .._err import gsl_error
