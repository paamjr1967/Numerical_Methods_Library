"""Translated from matrix/rowcol.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_complex_const_view, _gsl_vector_complex_view, _gsl_vector_const_view, _gsl_vector_int_const_view, _gsl_vector_int_view, _gsl_vector_view, gsl_vector, gsl_vector_complex, gsl_vector_int

def gsl_matrix_complex_row(m, i):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * 2 * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_column(m, j):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j * 2)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_diagonal(m):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_subdiagonal(m, k):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * 2 * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_superdiagonal(m, k):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * 2)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_subrow(m, i, offset, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + 2 * (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_subcolumn(m, j, offset, n):
    view = _gsl_vector_complex_view(gsl_vector_complex(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + 2 * (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_row(m, i):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_column(m, j):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_diagonal(m):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    v = gsl_vector(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_subdiagonal(m, k):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_superdiagonal(m, k):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_subrow(m, i, offset, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_subcolumn(m, j, offset, n):
    view = _gsl_vector_view(gsl_vector(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_row(m, i):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_column(m, j):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_diagonal(m):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_subdiagonal(m, k):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_superdiagonal(m, k):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_subrow(m, i, offset, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_subcolumn(m, j, offset, n):
    view = _gsl_vector_int_view(gsl_vector_int(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_row(m, i):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * 2 * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_column(m, j):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j * 2)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_diagonal(m):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_subdiagonal(m, k):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * 2 * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_superdiagonal(m, k):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * 2)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_subrow(m, i, offset, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + 2 * (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_complex_const_subcolumn(m, j, offset, n):
    view = _gsl_vector_complex_const_view(gsl_vector_complex(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_complex(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + 2 * (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_row(m, i):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_column(m, j):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_diagonal(m):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    v = gsl_vector(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_subdiagonal(m, k):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_superdiagonal(m, k):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_subrow(m, i, offset, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_const_subcolumn(m, j, offset, n):
    view = _gsl_vector_const_view(gsl_vector(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_row(m, i):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_column(m, j):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_diagonal(m):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = m.data
    v.size = m.size1 if m.size1 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_subdiagonal(m, k):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if k >= m.size1:
        gsl_error('subdiagonal index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k * m.tda)
    v.size = m.size1 - k & 18446744073709551615 if m.size1 - k & 18446744073709551615 < m.size2 else m.size2
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_superdiagonal(m, k):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if k >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + k)
    v.size = m.size1 if m.size1 < m.size2 - k & 18446744073709551615 else m.size2 - k & 18446744073709551615
    v.stride = m.tda + 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_subrow(m, i, offset, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if i >= m.size1:
        gsl_error('row index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size2:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (i * m.tda + offset))
    v.size = n
    v.stride = 1
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view

def gsl_matrix_int_const_subcolumn(m, j, offset, n):
    view = _gsl_vector_int_const_view(gsl_vector_int(0, 0, None, None, 0))
    if j >= m.size2:
        gsl_error('column index is out of range', 4)
        return view
    elif n == 0:
        gsl_error('vector length n must be positive integer', 4)
        return view
    elif offset + n > m.size1:
        gsl_error('dimension n overflows matrix', 4)
        return view
    v = gsl_vector_int(0, 0, None, None, 0)
    v.data = (m.data[0], m.data[1] + (offset * m.tda + j))
    v.size = n
    v.stride = m.tda
    v.block = m.block
    v.owner = 0
    view.vector._set(v)
    return view
from .._err import gsl_error
