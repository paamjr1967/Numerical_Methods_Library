"""Translated from matrix/init.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fill
from .._types import gsl_matrix, gsl_matrix_complex, gsl_matrix_int

def gsl_matrix_complex_alloc(n1, n2):
    m = gsl_matrix_complex()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    block = gsl_block_complex_alloc(n1 * n2)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    m.data = block.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = block
    m.owner = 1
    return m

def gsl_matrix_complex_calloc(n1, n2):
    m = gsl_matrix_complex_alloc(n1, n2)
    if m is None:
        return None
    _fill(m.data, 2 * n1 * n2, 0.0)
    for i in range(2 * n1 * n2):
        m.data[0][m.data[1] + i] = 0.0
    return m

def gsl_matrix_complex_alloc_from_block(block, offset, n1, n2, d2):
    if d2 < n2:
        gsl_error('matrix dimension d2 must be greater than n2', 4)
        return None
    elif block.size < offset + n1 * d2:
        gsl_error('matrix size exceeds available block size', 4)
        return None
    m = gsl_matrix_complex()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (block.data[0], block.data[1] + 2 * offset)
    m.size1 = n1
    m.size2 = n2
    m.tda = d2
    m.block = block
    m.owner = 0
    return m

def gsl_matrix_complex_alloc_from_matrix(mm, k1, k2, n1, n2):
    if k1 + n1 > mm.size1:
        gsl_error('submatrix dimension 1 exceeds size of original', 4)
        return None
    elif k2 + n2 > mm.size2:
        gsl_error('submatrix dimension 2 exceeds size of original', 4)
        return None
    m = gsl_matrix_complex()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (mm.data[0], mm.data[1] + k1 * mm.tda + k2)
    m.size1 = n1
    m.size2 = n2
    m.tda = mm.tda
    m.block = mm.block
    m.owner = 0
    return m

def gsl_matrix_complex_free(m):
    if not m is not None:
        return
    if m.owner:
        gsl_block_complex_free(m.block)

def gsl_matrix_complex_set_identity(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = [0.0, 0.0]
    one = [1.0, 0.0]
    for i in range(p):
        for j in range(q):
            data[0][data[1] + 2 * (i * tda + j):data[1] + 2 * (i * tda + j) + 2] = list(one) if i == j else list(zero)

def gsl_matrix_complex_set_zero(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = [0.0, 0.0]
    for i in range(p):
        for j in range(q):
            data[0][data[1] + 2 * (i * tda + j):data[1] + 2 * (i * tda + j) + 2] = zero

def gsl_matrix_complex_set_all(m, x):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    for i in range(p):
        for j in range(q):
            data[0][data[1] + 2 * (i * tda + j):data[1] + 2 * (i * tda + j) + 2] = x

def gsl_matrix_alloc(n1, n2):
    m = gsl_matrix()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    block = gsl_block_alloc(n1 * n2)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    m.data = block.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = block
    m.owner = 1
    return m

def gsl_matrix_calloc(n1, n2):
    m = gsl_matrix_alloc(n1, n2)
    if m is None:
        return None
    _fill(m.data, n1 * n2, 0.0)
    for i in range(n1 * n2):
        m.data[0][m.data[1] + i] = 0.0
    return m

def gsl_matrix_alloc_from_block(block, offset, n1, n2, d2):
    if d2 < n2:
        gsl_error('matrix dimension d2 must be greater than n2', 4)
        return None
    elif block.size < offset + n1 * d2:
        gsl_error('matrix size exceeds available block size', 4)
        return None
    m = gsl_matrix()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (block.data[0], block.data[1] + offset)
    m.size1 = n1
    m.size2 = n2
    m.tda = d2
    m.block = block
    m.owner = 0
    return m

def gsl_matrix_alloc_from_matrix(mm, k1, k2, n1, n2):
    if k1 + n1 > mm.size1:
        gsl_error('submatrix dimension 1 exceeds size of original', 4)
        return None
    elif k2 + n2 > mm.size2:
        gsl_error('submatrix dimension 2 exceeds size of original', 4)
        return None
    m = gsl_matrix()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (mm.data[0], mm.data[1] + k1 * mm.tda + k2)
    m.size1 = n1
    m.size2 = n2
    m.tda = mm.tda
    m.block = mm.block
    m.owner = 0
    return m

def gsl_matrix_free(m):
    if not m is not None:
        return
    if m.owner:
        gsl_block_free(m.block)

def gsl_matrix_set_identity(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = 0.0
    one = 1.0
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = one if i == j else zero

def gsl_matrix_set_zero(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = 0.0
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = zero

def gsl_matrix_set_all(m, x):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = x

def gsl_matrix_int_alloc(n1, n2):
    m = gsl_matrix_int()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    block = gsl_block_int_alloc(n1 * n2)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    m.data = block.data
    m.size1 = n1
    m.size2 = n2
    m.tda = n2
    m.block = block
    m.owner = 1
    return m

def gsl_matrix_int_calloc(n1, n2):
    m = gsl_matrix_int_alloc(n1, n2)
    if m is None:
        return None
    _fill(m.data, n1 * n2, 0)
    for i in range(n1 * n2):
        m.data[0][m.data[1] + i] = 0
    return m

def gsl_matrix_int_alloc_from_block(block, offset, n1, n2, d2):
    if d2 < n2:
        gsl_error('matrix dimension d2 must be greater than n2', 4)
        return None
    elif block.size < offset + n1 * d2:
        gsl_error('matrix size exceeds available block size', 4)
        return None
    m = gsl_matrix_int()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (block.data[0], block.data[1] + offset)
    m.size1 = n1
    m.size2 = n2
    m.tda = d2
    m.block = block
    m.owner = 0
    return m

def gsl_matrix_int_alloc_from_matrix(mm, k1, k2, n1, n2):
    if k1 + n1 > mm.size1:
        gsl_error('submatrix dimension 1 exceeds size of original', 4)
        return None
    elif k2 + n2 > mm.size2:
        gsl_error('submatrix dimension 2 exceeds size of original', 4)
        return None
    m = gsl_matrix_int()
    if m is None:
        gsl_error('failed to allocate space for matrix struct', 8)
        return None
    m.data = (mm.data[0], mm.data[1] + k1 * mm.tda + k2)
    m.size1 = n1
    m.size2 = n2
    m.tda = mm.tda
    m.block = mm.block
    m.owner = 0
    return m

def gsl_matrix_int_free(m):
    if not m is not None:
        return
    if m.owner:
        gsl_block_int_free(m.block)

def gsl_matrix_int_set_identity(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = 0
    one = 1
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = one if i == j else zero

def gsl_matrix_int_set_zero(m):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    zero = 0
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = zero

def gsl_matrix_int_set_all(m, x):
    data = m.data
    p = m.size1
    q = m.size2
    tda = m.tda
    for i in range(p):
        for j in range(q):
            data[0][data[1] + (i * tda + j)] = x
from ..block.init import gsl_block_alloc, gsl_block_complex_alloc, gsl_block_complex_free, gsl_block_free, gsl_block_int_alloc, gsl_block_int_free
from .._err import gsl_error
