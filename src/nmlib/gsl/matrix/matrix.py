"""Translated from matrix/matrix.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_matrix_complex_get(m, i, j):
    if _vector.gsl_check_range and True:
        zero = [0.0] + [0.0] * 1
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return zero
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return zero
    return m.data[0][m.data[1] + 2 * (i * m.tda + j):m.data[1] + 2 * (i * m.tda + j) + 2]

def gsl_matrix_complex_set(m, i, j, x):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return
    m.data[0][m.data[1] + 2 * (i * m.tda + j):m.data[1] + 2 * (i * m.tda + j) + 2] = x

def gsl_matrix_complex_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + 2 * (i * m.tda + j))

def gsl_matrix_complex_const_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + 2 * (i * m.tda + j))

def gsl_matrix_get(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return 0.0
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return 0.0
    return m.data[0][m.data[1] + (i * m.tda + j)]

def gsl_matrix_set(m, i, j, x):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return
    m.data[0][m.data[1] + (i * m.tda + j)] = x

def gsl_matrix_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + (i * m.tda + j))

def gsl_matrix_const_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + (i * m.tda + j))

def gsl_matrix_int_get(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return 0
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return 0
    return m.data[0][m.data[1] + (i * m.tda + j)]

def gsl_matrix_int_set(m, i, j, x):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return
    m.data[0][m.data[1] + (i * m.tda + j)] = x

def gsl_matrix_int_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + (i * m.tda + j))

def gsl_matrix_int_const_ptr(m, i, j):
    if _vector.gsl_check_range and True:
        if i >= m.size1:
            gsl_error('first index out of range', 4)
            return None
        elif j >= m.size2:
            gsl_error('second index out of range', 4)
            return None
    return (m.data[0], m.data[1] + (i * m.tda + j))
from .._err import gsl_error
from ..vector import vector as _vector
