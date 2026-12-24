"""Translated from vector/swap.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_vector_complex_swap(v, w):
    d1 = v.data
    d1_b, d1_o = d1 or _N
    d2 = w.data
    d2_b, d2_o = d2 or _N
    size = v.size
    s1 = 2 * v.stride
    s2 = 2 * w.stride
    if v.size != w.size:
        gsl_error('vector lengths must be equal', 4)
        return 4
    for i in range(size):
        for k in range(2):
            tmp = d1_b[d1_o + (i * s1 + k)]
            d1_b[d1_o + (i * s1 + k)] = d2_b[d2_o + (i * s2 + k)]
            d2_b[d2_o + (i * s2 + k)] = tmp
    return 0

def gsl_vector_complex_swap_elements(v, i, j):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    if i >= size:
        gsl_error('first index is out of range', 4)
        return 4
    if j >= size:
        gsl_error('second index is out of range', 4)
        return 4
    if i != j:
        s = 2 * stride
        for k in range(2):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_complex_reverse(v):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    s = 2 * stride
    for i in range(size // 2):
        j = size - i - 1 & 18446744073709551615
        for k in range(2):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_swap(v, w):
    d1 = v.data
    d1_b, d1_o = d1 or _N
    d2 = w.data
    d2_b, d2_o = d2 or _N
    size = v.size
    s1 = v.stride
    s2 = w.stride
    if v.size != w.size:
        gsl_error('vector lengths must be equal', 4)
        return 4
    for i in range(size):
        for k in range(1):
            tmp = d1_b[d1_o + (i * s1 + k)]
            d1_b[d1_o + (i * s1 + k)] = d2_b[d2_o + (i * s2 + k)]
            d2_b[d2_o + (i * s2 + k)] = tmp
    return 0

def gsl_vector_swap_elements(v, i, j):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    if i >= size:
        gsl_error('first index is out of range', 4)
        return 4
    if j >= size:
        gsl_error('second index is out of range', 4)
        return 4
    if i != j:
        s = stride
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_reverse(v):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    s = stride
    for i in range(size // 2):
        j = size - i - 1 & 18446744073709551615
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_uint_swap(v, w):
    d1 = v.data
    d1_b, d1_o = d1 or _N
    d2 = w.data
    d2_b, d2_o = d2 or _N
    size = v.size
    s1 = v.stride
    s2 = w.stride
    if v.size != w.size:
        gsl_error('vector lengths must be equal', 4)
        return 4
    for i in range(size):
        for k in range(1):
            tmp = d1_b[d1_o + (i * s1 + k)]
            d1_b[d1_o + (i * s1 + k)] = d2_b[d2_o + (i * s2 + k)]
            d2_b[d2_o + (i * s2 + k)] = tmp
    return 0

def gsl_vector_uint_swap_elements(v, i, j):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    if i >= size:
        gsl_error('first index is out of range', 4)
        return 4
    if j >= size:
        gsl_error('second index is out of range', 4)
        return 4
    if i != j:
        s = stride
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_uint_reverse(v):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    s = stride
    for i in range(size // 2):
        j = size - i - 1 & 18446744073709551615
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_int_swap(v, w):
    d1 = v.data
    d1_b, d1_o = d1 or _N
    d2 = w.data
    d2_b, d2_o = d2 or _N
    size = v.size
    s1 = v.stride
    s2 = w.stride
    if v.size != w.size:
        gsl_error('vector lengths must be equal', 4)
        return 4
    for i in range(size):
        for k in range(1):
            tmp = d1_b[d1_o + (i * s1 + k)]
            d1_b[d1_o + (i * s1 + k)] = d2_b[d2_o + (i * s2 + k)]
            d2_b[d2_o + (i * s2 + k)] = tmp
    return 0

def gsl_vector_int_swap_elements(v, i, j):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    if i >= size:
        gsl_error('first index is out of range', 4)
        return 4
    if j >= size:
        gsl_error('second index is out of range', 4)
        return 4
    if i != j:
        s = stride
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0

def gsl_vector_int_reverse(v):
    data = v.data
    data_b, data_o = data or _N
    size = v.size
    stride = v.stride
    s = stride
    for i in range(size // 2):
        j = size - i - 1 & 18446744073709551615
        for k in range(1):
            tmp = data_b[data_o + (j * s + k)]
            data_b[data_o + (j * s + k)] = data_b[data_o + (i * s + k)]
            data_b[data_o + (i * s + k)] = tmp
    return 0
from .._err import gsl_error
