"""Translated from vector/view.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_complex_const_view, _gsl_vector_complex_view, _gsl_vector_const_view, _gsl_vector_int_const_view, _gsl_vector_int_view, _gsl_vector_uint_const_view, _gsl_vector_uint_view, _gsl_vector_view, gsl_vector, gsl_vector_complex, gsl_vector_int, gsl_vector_uint

def gsl_vector_complex_view_array(base, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_complex_view_array_with_stride(base, stride, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_view_array(base, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    v = gsl_vector(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_view_array_with_stride(base, stride, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_uint_view_array(base, n):
    view = _gsl_vector_uint_view(gsl_vector_uint(0, 0, None, None, 0))
    v = gsl_vector_uint(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_uint_view_array_with_stride(base, stride, n):
    view = _gsl_vector_uint_view(gsl_vector_uint(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_uint(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_int_view_array(base, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_int_view_array_with_stride(base, stride, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_complex_const_view_array(base, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_complex_const_view_array_with_stride(base, stride, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_const_view_array(base, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    v = gsl_vector(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_const_view_array_with_stride(base, stride, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_uint_const_view_array(base, n):
    view = _gsl_vector_uint_const_view(gsl_vector_uint(0, 0, None, None, 0))
    v = gsl_vector_uint(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_uint_const_view_array_with_stride(base, stride, n):
    view = _gsl_vector_uint_const_view(gsl_vector_uint(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_uint(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_int_const_view_array(base, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = 1
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_vector_int_const_view_array_with_stride(base, stride, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = base
    v.size = n
    v.stride = stride
    v.block = None
    v.owner = 0
    view.vector._set(v)
    return view
from .._err import gsl_error
