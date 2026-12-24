"""Translated from sort/sortvec.c of the GNU Scientific Library 2.9.
Copyright (C) 1999  Thomas Walter
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def my_downheap(data, stride, N, k):
    data_b, data_o = data or _N
    v = data_b[data_o + k * stride]
    while k <= N // 2:
        j = 2 * k
        if j < N and data_b[data_o + j * stride] < data_b[data_o + (j + 1) * stride]:
            j += 1
        if not v < data_b[data_o + j * stride]:
            break
        data_b[data_o + k * stride] = data_b[data_o + j * stride]
        k = j
    data_b[data_o + k * stride] = v

def my_downheap2(data1, stride1, data2, stride2, N, k):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    v1 = data1_b[data1_o + k * stride1]
    v2 = data2_b[data2_o + k * stride2]
    while k <= N // 2:
        j = 2 * k
        if j < N and data1_b[data1_o + j * stride1] < data1_b[data1_o + (j + 1) * stride1]:
            j += 1
        if not v1 < data1_b[data1_o + j * stride1]:
            break
        data1_b[data1_o + k * stride1] = data1_b[data1_o + j * stride1]
        data2_b[data2_o + k * stride2] = data2_b[data2_o + j * stride2]
        k = j
    data1_b[data1_o + k * stride1] = v1
    data2_b[data2_o + k * stride2] = v2

def gsl_sort(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        my_downheap(data, stride, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = data_b[data_o + 0 * stride]
        data_b[data_o + 0 * stride] = data_b[data_o + N * stride]
        data_b[data_o + N * stride] = tmp
        N = N - 1 & 18446744073709551615
        my_downheap(data, stride, N, 0)

def gsl_sort_vector(v):
    gsl_sort(v.data, v.stride, v.size)

def gsl_sort2(data1, stride1, data2, stride2, n):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    if n == 0:
        return
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        my_downheap2(data1, stride1, data2, stride2, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = data1_b[data1_o + 0 * stride1]
        data1_b[data1_o + 0 * stride1] = data1_b[data1_o + N * stride1]
        data1_b[data1_o + N * stride1] = tmp
        tmp = data2_b[data2_o + 0 * stride2]
        data2_b[data2_o + 0 * stride2] = data2_b[data2_o + N * stride2]
        data2_b[data2_o + N * stride2] = tmp
        N = N - 1 & 18446744073709551615
        my_downheap2(data1, stride1, data2, stride2, N, 0)

def gsl_sort_vector2(v1, v2):
    gsl_sort2(v1.data, v1.stride, v2.data, v2.stride, v1.size)

def my_int_downheap(data, stride, N, k):
    data_b, data_o = data or _N
    v = data_b[data_o + k * stride]
    while k <= N // 2:
        j = 2 * k
        if j < N and data_b[data_o + j * stride] < data_b[data_o + (j + 1) * stride]:
            j += 1
        if not v < data_b[data_o + j * stride]:
            break
        data_b[data_o + k * stride] = data_b[data_o + j * stride]
        k = j
    data_b[data_o + k * stride] = v

def my_int_downheap2(data1, stride1, data2, stride2, N, k):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    v1 = data1_b[data1_o + k * stride1]
    v2 = data2_b[data2_o + k * stride2]
    while k <= N // 2:
        j = 2 * k
        if j < N and data1_b[data1_o + j * stride1] < data1_b[data1_o + (j + 1) * stride1]:
            j += 1
        if not v1 < data1_b[data1_o + j * stride1]:
            break
        data1_b[data1_o + k * stride1] = data1_b[data1_o + j * stride1]
        data2_b[data2_o + k * stride2] = data2_b[data2_o + j * stride2]
        k = j
    data1_b[data1_o + k * stride1] = v1
    data2_b[data2_o + k * stride2] = v2

def gsl_sort_int(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        my_int_downheap(data, stride, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = data_b[data_o + 0 * stride]
        data_b[data_o + 0 * stride] = data_b[data_o + N * stride]
        data_b[data_o + N * stride] = tmp
        N = N - 1 & 18446744073709551615
        my_int_downheap(data, stride, N, 0)

def gsl_sort_vector_int(v):
    gsl_sort_int(v.data, v.stride, v.size)

def gsl_sort2_int(data1, stride1, data2, stride2, n):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    if n == 0:
        return
    N = n - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        my_int_downheap2(data1, stride1, data2, stride2, N, k)
        if not k > 0:
            break
    while N > 0:
        tmp = data1_b[data1_o + 0 * stride1]
        data1_b[data1_o + 0 * stride1] = data1_b[data1_o + N * stride1]
        data1_b[data1_o + N * stride1] = tmp
        tmp = data2_b[data2_o + 0 * stride2]
        data2_b[data2_o + 0 * stride2] = data2_b[data2_o + N * stride2]
        data2_b[data2_o + N * stride2] = tmp
        N = N - 1 & 18446744073709551615
        my_int_downheap2(data1, stride1, data2, stride2, N, 0)

def gsl_sort_vector2_int(v1, v2):
    gsl_sort2_int(v1.data, v1.stride, v2.data, v2.stride, v1.size)
