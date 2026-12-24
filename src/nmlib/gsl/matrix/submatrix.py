"""Translated from matrix/submatrix.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_matrix_complex_const_view, _gsl_matrix_complex_view, _gsl_matrix_const_view, _gsl_matrix_int_const_view, _gsl_matrix_int_view, _gsl_matrix_view, gsl_matrix, gsl_matrix_complex, gsl_matrix_int

def gsl_matrix_complex_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_complex_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix_complex(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + 2 * (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view

def gsl_matrix_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_view(gsl_matrix(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view

def gsl_matrix_int_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_int_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix_int(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view

def gsl_matrix_complex_const_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_complex_const_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix_complex(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + 2 * (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view

def gsl_matrix_const_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_const_view(gsl_matrix(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view

def gsl_matrix_int_const_submatrix(m, i, j, n1, n2):
    view = _gsl_matrix_int_const_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif i + n1 > m.size1:
        gsl_error('first dimension overflows matrix', 4)
        return view
    elif j + n2 > m.size2:
        gsl_error('second dimension overflows matrix', 4)
        return view
    s = gsl_matrix_int(0, 0, 0, None, None, 0)
    s.data = (m.data[0], m.data[1] + (i * m.tda + j))
    s.size1 = n1
    s.size2 = n2
    s.tda = m.tda
    s.block = m.block
    s.owner = 0
    view.matrix._set(s)
    return view
from .._err import gsl_error
