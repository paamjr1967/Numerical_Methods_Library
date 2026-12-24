"""Translated from vector/prop.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_vector_complex_equal(u, v):
    n = v.size
    stride_u = u.stride
    stride_v = v.stride
    if u.size != v.size:
        gsl_error('vectors must have same length', 19)
        return 0
    for j in range(n):
        for k in range(2):
            if u.data[0][u.data[1] + (2 * stride_u * j + k)] != v.data[0][v.data[1] + (2 * stride_v * j + k)]:
                return 0
    return 1

def gsl_vector_complex_isnull(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(2):
            if v.data[0][v.data[1] + (2 * stride * j + k)] != 0.0:
                return 0
    return 1

def gsl_vector_complex_ispos(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(2):
            if v.data[0][v.data[1] + (2 * stride * j + k)] <= 0.0:
                return 0
    return 1

def gsl_vector_complex_isneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(2):
            if v.data[0][v.data[1] + (2 * stride * j + k)] >= 0.0:
                return 0
    return 1

def gsl_vector_complex_isnonneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(2):
            if v.data[0][v.data[1] + (2 * stride * j + k)] < 0.0:
                return 0
    return 1

def gsl_vector_equal(u, v):
    n = v.size
    stride_u = u.stride
    stride_v = v.stride
    if u.size != v.size:
        gsl_error('vectors must have same length', 19)
        return 0
    for j in range(n):
        for k in range(1):
            if u.data[0][u.data[1] + (stride_u * j + k)] != v.data[0][v.data[1] + (stride_v * j + k)]:
                return 0
    return 1

def gsl_vector_isnull(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] != 0.0:
                return 0
    return 1

def gsl_vector_ispos(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] <= 0.0:
                return 0
    return 1

def gsl_vector_isneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] >= 0.0:
                return 0
    return 1

def gsl_vector_isnonneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] < 0.0:
                return 0
    return 1

def gsl_vector_uint_equal(u, v):
    n = v.size
    stride_u = u.stride
    stride_v = v.stride
    if u.size != v.size:
        gsl_error('vectors must have same length', 19)
        return 0
    for j in range(n):
        for k in range(1):
            if u.data[0][u.data[1] + (stride_u * j + k)] != v.data[0][v.data[1] + (stride_v * j + k)]:
                return 0
    return 1

def gsl_vector_uint_isnull(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] != 0.0:
                return 0
    return 1

def gsl_vector_uint_ispos(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] <= 0.0:
                return 0
    return 1

def gsl_vector_uint_isneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] >= 0.0:
                return 0
    return 1

def gsl_vector_uint_isnonneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] < 0.0:
                return 0
    return 1

def gsl_vector_int_equal(u, v):
    n = v.size
    stride_u = u.stride
    stride_v = v.stride
    if u.size != v.size:
        gsl_error('vectors must have same length', 19)
        return 0
    for j in range(n):
        for k in range(1):
            if u.data[0][u.data[1] + (stride_u * j + k)] != v.data[0][v.data[1] + (stride_v * j + k)]:
                return 0
    return 1

def gsl_vector_int_isnull(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] != 0.0:
                return 0
    return 1

def gsl_vector_int_ispos(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] <= 0.0:
                return 0
    return 1

def gsl_vector_int_isneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] >= 0.0:
                return 0
    return 1

def gsl_vector_int_isnonneg(v):
    n = v.size
    stride = v.stride
    for j in range(n):
        for k in range(1):
            if v.data[0][v.data[1] + (stride * j + k)] < 0.0:
                return 0
    return 1
from .._err import gsl_error
