"""Translated from vector/subvector.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_complex_const_view, _gsl_vector_complex_view, _gsl_vector_const_view, _gsl_vector_int_const_view, _gsl_vector_int_view, _gsl_vector_uint_const_view, _gsl_vector_uint_view, _gsl_vector_view, gsl_vector, gsl_vector_complex, gsl_vector_int, gsl_vector_uint

def gsl_vector_complex_subvector(v, offset, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_complex(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 2 * v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_complex_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_complex(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 2 * v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_subvector(v, offset, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_uint_subvector(v, offset, n):
    view = _gsl_vector_uint_view(gsl_vector_uint(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_uint(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_uint_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_uint_view(gsl_vector_uint(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_uint(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_int_subvector(v, offset, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_int(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_int_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_int(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_complex_const_subvector(v, offset, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_complex(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 2 * v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_complex_const_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_complex(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 2 * v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_const_subvector(v, offset, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_const_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_uint_const_subvector(v, offset, n):
    view = _gsl_vector_uint_const_view(gsl_vector_uint(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_uint(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_uint_const_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_uint_const_view(gsl_vector_uint(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_uint(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_int_const_subvector(v, offset, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_int(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view

def gsl_vector_int_const_subvector_with_stride(v, offset, stride, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return view
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= v.size:
        gsl_error('view would extend past end of vector', 4)
        return view
    s = gsl_vector_int(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + v.stride * offset)
    s.size = n
    s.stride = v.stride * stride
    s.block = v.block
    s.owner = 0
    view.vector._set(s)
    return view
from .._err import gsl_error
