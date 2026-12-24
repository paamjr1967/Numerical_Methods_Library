"""Translated from sort/subsetind.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_sort_smallest_index(p, k, src, stride, n):
    p_b, p_o = p or _N
    src_b, src_o = src or _N
    if k > n:
        gsl_error('subset length k exceeds vector length n', 4)
        return 4
    if k == 0 or n == 0:
        return 0
    j = 1
    xbound = src_b[src_o + 0 * stride]
    p_b[p_o] = 0
    for i in range(1, n):
        xi = src_b[src_o + i * stride]
        if j < k:
            j += 1
        elif xi >= xbound:
            continue
        for i1 in range(j - 1 & 18446744073709551615, 0, -1):
            if xi > src_b[src_o + p_b[p_o + (i1 - 1)] * stride]:
                break
            p_b[p_o + i1] = p_b[p_o + (i1 - 1)]
        else:
            i1 = min(j - 1 & 18446744073709551615, 0)
        p_b[p_o + i1] = i
        xbound = src_b[src_o + p_b[p_o + (j - 1)] * stride]
    return 0

def gsl_sort_vector_smallest_index(p, k, v):
    return gsl_sort_smallest_index(p, k, v.data, v.stride, v.size)

def gsl_sort_largest_index(p, k, src, stride, n):
    p_b, p_o = p or _N
    src_b, src_o = src or _N
    if k > n:
        gsl_error('subset length k exceeds vector length n', 4)
        return 4
    if k == 0 or n == 0:
        return 0
    j = 1
    xbound = src_b[src_o + 0 * stride]
    p_b[p_o] = 0
    for i in range(1, n):
        xi = src_b[src_o + i * stride]
        if j < k:
            j += 1
        elif xi <= xbound:
            continue
        for i1 in range(j - 1 & 18446744073709551615, 0, -1):
            if xi < src_b[src_o + stride * p_b[p_o + (i1 - 1)]]:
                break
            p_b[p_o + i1] = p_b[p_o + (i1 - 1)]
        else:
            i1 = min(j - 1 & 18446744073709551615, 0)
        p_b[p_o + i1] = i
        xbound = src_b[src_o + stride * p_b[p_o + (j - 1)]]
    return 0

def gsl_sort_vector_largest_index(p, k, v):
    return gsl_sort_largest_index(p, k, v.data, v.stride, v.size)

def gsl_sort_int_smallest_index(p, k, src, stride, n):
    p_b, p_o = p or _N
    src_b, src_o = src or _N
    if k > n:
        gsl_error('subset length k exceeds vector length n', 4)
        return 4
    if k == 0 or n == 0:
        return 0
    j = 1
    xbound = src_b[src_o + 0 * stride]
    p_b[p_o] = 0
    for i in range(1, n):
        xi = src_b[src_o + i * stride]
        if j < k:
            j += 1
        elif xi >= xbound:
            continue
        for i1 in range(j - 1 & 18446744073709551615, 0, -1):
            if xi > src_b[src_o + p_b[p_o + (i1 - 1)] * stride]:
                break
            p_b[p_o + i1] = p_b[p_o + (i1 - 1)]
        else:
            i1 = min(j - 1 & 18446744073709551615, 0)
        p_b[p_o + i1] = i
        xbound = src_b[src_o + p_b[p_o + (j - 1)] * stride]
    return 0

def gsl_sort_vector_int_smallest_index(p, k, v):
    return gsl_sort_int_smallest_index(p, k, v.data, v.stride, v.size)

def gsl_sort_int_largest_index(p, k, src, stride, n):
    p_b, p_o = p or _N
    src_b, src_o = src or _N
    if k > n:
        gsl_error('subset length k exceeds vector length n', 4)
        return 4
    if k == 0 or n == 0:
        return 0
    j = 1
    xbound = src_b[src_o + 0 * stride]
    p_b[p_o] = 0
    for i in range(1, n):
        xi = src_b[src_o + i * stride]
        if j < k:
            j += 1
        elif xi <= xbound:
            continue
        for i1 in range(j - 1 & 18446744073709551615, 0, -1):
            if xi < src_b[src_o + stride * p_b[p_o + (i1 - 1)]]:
                break
            p_b[p_o + i1] = p_b[p_o + (i1 - 1)]
        else:
            i1 = min(j - 1 & 18446744073709551615, 0)
        p_b[p_o + i1] = i
        xbound = src_b[src_o + stride * p_b[p_o + (j - 1)]]
    return 0

def gsl_sort_vector_int_largest_index(p, k, v):
    return gsl_sort_int_largest_index(p, k, v.data, v.stride, v.size)
from .._err import gsl_error
