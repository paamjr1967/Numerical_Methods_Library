"""Translated from vector/vector.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
GNU General Public License, version 3 or later.
"""
gsl_check_range = 1

def gsl_vector_get(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return 0.0
    return v.data[0][v.data[1] + i * v.stride]

def gsl_vector_set(v, i, x):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return
    v.data[0][v.data[1] + i * v.stride] = x

def gsl_vector_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)

def gsl_vector_const_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)

def gsl_vector_complex_get(v, i):
    if gsl_check_range and i >= v.size:
        zero = [0.0] + [0.0] * 1
        gsl_error('index out of range', 4)
        return zero
    return v.data[0][v.data[1] + 2 * i * v.stride:v.data[1] + 2 * i * v.stride + 2]

def gsl_vector_complex_set(v, i, z):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return
    v.data[0][v.data[1] + 2 * i * v.stride:v.data[1] + 2 * i * v.stride + 2] = z

def gsl_vector_complex_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + 2 * i * v.stride)

def gsl_vector_complex_const_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + 2 * i * v.stride)

def gsl_vector_uint_get(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return 0
    return v.data[0][v.data[1] + i * v.stride]

def gsl_vector_uint_set(v, i, x):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return
    v.data[0][v.data[1] + i * v.stride] = x

def gsl_vector_uint_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)

def gsl_vector_uint_const_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)

def gsl_vector_int_get(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return 0
    return v.data[0][v.data[1] + i * v.stride]

def gsl_vector_int_set(v, i, x):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return
    v.data[0][v.data[1] + i * v.stride] = x

def gsl_vector_int_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)

def gsl_vector_int_const_ptr(v, i):
    if gsl_check_range and i >= v.size:
        gsl_error('index out of range', 4)
        return None
    return (v.data[0], v.data[1] + i * v.stride)
from .._err import gsl_error
