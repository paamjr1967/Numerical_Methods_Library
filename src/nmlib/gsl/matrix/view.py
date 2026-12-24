"""Translated from matrix/view.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_matrix_complex_const_view, _gsl_matrix_complex_view, _gsl_matrix_const_view, _gsl_matrix_int_const_view, _gsl_matrix_int_view, _gsl_matrix_view, gsl_matrix, gsl_matrix_complex, gsl_matrix_int

def gsl_matrix_complex_view_array(array, n1, n2):
    view = _gsl_matrix_complex_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_complex_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_view_vector(v, n1, n2):
    view = _gsl_matrix_complex_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_complex_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_view_array(array, n1, n2):
    view = _gsl_matrix_view(gsl_matrix(0, 0, 0, None, None, 0))
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_view(gsl_matrix(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_view_vector(v, n1, n2):
    view = _gsl_matrix_view(gsl_matrix(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_view(gsl_matrix(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_view_array(array, n1, n2):
    view = _gsl_matrix_int_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_int_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_view_vector(v, n1, n2):
    view = _gsl_matrix_int_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_int_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_const_view_array(array, n1, n2):
    view = _gsl_matrix_complex_const_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_const_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_complex_const_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_const_view_vector(v, n1, n2):
    view = _gsl_matrix_complex_const_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_complex_const_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_complex_const_view(gsl_matrix_complex(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_complex(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_const_view_array(array, n1, n2):
    view = _gsl_matrix_const_view(gsl_matrix(0, 0, 0, None, None, 0))
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_const_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_const_view(gsl_matrix(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_const_view_vector(v, n1, n2):
    view = _gsl_matrix_const_view(gsl_matrix(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_const_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_const_view(gsl_matrix(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_const_view_array(array, n1, n2):
    view = _gsl_matrix_int_const_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = array
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_const_view_array_with_tda(base, n1, n2, tda):
    view = _gsl_matrix_int_const_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = base
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = None
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_const_view_vector(v, n1, n2):
    view = _gsl_matrix_int_const_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n1 * n2 > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view

def gsl_matrix_int_const_view_vector_with_tda(v, n1, n2, tda):
    view = _gsl_matrix_int_const_view(gsl_matrix_int(0, 0, 0, None, None, 0))
    if v.stride != 1:
        gsl_error('vector must have unit stride', 4)
        return view
    elif n2 > tda:
        gsl_error('matrix dimension n2 must not exceed tda', 4)
        return view
    elif n1 * tda > v.size:
        gsl_error('matrix size exceeds size of original', 4)
        return view
    m = gsl_matrix_int(0, 0, 0, None, None, 0)
    m.data = v.data
    m.size1 = n1
    m.size2 = n2
    m.tda = tda
    m.block = v.block
    m.owner = 0
    view.matrix._set(m)
    return view
from .._err import gsl_error
