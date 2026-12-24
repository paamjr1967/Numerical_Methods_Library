"""Translated from vector/reim.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_const_view, _gsl_vector_view, gsl_vector

def gsl_vector_complex_real(v):
    s = gsl_vector(0, 0, None, None, 0)
    s.data = v.data
    s.size = v.size
    s.stride = 2 * v.stride
    s.block = None
    s.owner = 0
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    view.vector._set(s)
    return view

def gsl_vector_complex_imag(v):
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 1)
    s.size = v.size
    s.stride = 2 * v.stride
    s.block = None
    s.owner = 0
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    view.vector._set(s)
    return view

def gsl_vector_complex_const_real(v):
    s = gsl_vector(0, 0, None, None, 0)
    s.data = v.data
    s.size = v.size
    s.stride = 2 * v.stride
    s.block = None
    s.owner = 0
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    view.vector._set(s)
    return view

def gsl_vector_complex_const_imag(v):
    s = gsl_vector(0, 0, None, None, 0)
    s.data = (v.data[0], v.data[1] + 1)
    s.size = v.size
    s.stride = 2 * v.stride
    s.block = None
    s.owner = 0
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    view.vector._set(s)
    return view
