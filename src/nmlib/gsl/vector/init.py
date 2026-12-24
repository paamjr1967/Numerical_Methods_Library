"""Translated from vector/init.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fill
from .._types import gsl_vector, gsl_vector_complex, gsl_vector_int, gsl_vector_uint

def gsl_vector_complex_alloc(n):
    v = gsl_vector_complex()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    block = gsl_block_complex_alloc(n)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    v.data = block.data
    v.size = n
    v.stride = 1
    v.block = block
    v.owner = 1
    return v

def gsl_vector_complex_calloc(n):
    v = gsl_vector_complex_alloc(n)
    if v is None:
        return None
    _fill(v.data, 2 * n, 0.0)
    for i in range(2 * n):
        v.data[0][v.data[1] + i] = 0.0
    return v

def gsl_vector_complex_alloc_from_block(block, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if block.size <= offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_complex()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (block.data[0], block.data[1] + 2 * offset)
    v.size = n
    v.stride = stride
    v.block = block
    v.owner = 0
    return v

def gsl_vector_complex_alloc_from_vector(w, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= w.size:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_complex()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (w.data[0], w.data[1] + 2 * w.stride * offset)
    v.size = n
    v.stride = stride * w.stride
    v.block = w.block
    v.owner = 0
    return v

def gsl_vector_complex_free(v):
    if not v is not None:
        return
    if v.owner:
        gsl_block_complex_free(v.block)

def gsl_vector_complex_set_all(v, x):
    data = v.data
    n = v.size
    stride = v.stride
    for i in range(n):
        data[0][data[1] + 2 * i * stride:data[1] + 2 * i * stride + 2] = x

def gsl_vector_complex_set_zero(v):
    data = v.data
    n = v.size
    stride = v.stride
    zero = [0.0, 0.0]
    for i in range(n):
        data[0][data[1] + 2 * i * stride:data[1] + 2 * i * stride + 2] = zero

def gsl_vector_complex_set_basis(v, i):
    data = v.data
    n = v.size
    stride = v.stride
    zero = [0.0, 0.0]
    one = [1.0, 0.0]
    if i >= n:
        gsl_error('index out of range', 4)
        return 4
    for k in range(n):
        data[0][data[1] + 2 * k * stride:data[1] + 2 * k * stride + 2] = zero
    data[0][data[1] + 2 * i * stride:data[1] + 2 * i * stride + 2] = one
    return 0

def gsl_vector_alloc(n):
    v = gsl_vector()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    block = gsl_block_alloc(n)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    v.data = block.data
    v.size = n
    v.stride = 1
    v.block = block
    v.owner = 1
    return v

def gsl_vector_calloc(n):
    v = gsl_vector_alloc(n)
    if v is None:
        return None
    _fill(v.data, n, 0.0)
    for i in range(n):
        v.data[0][v.data[1] + i] = 0.0
    return v

def gsl_vector_alloc_from_block(block, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if block.size <= offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (block.data[0], block.data[1] + offset)
    v.size = n
    v.stride = stride
    v.block = block
    v.owner = 0
    return v

def gsl_vector_alloc_from_vector(w, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= w.size:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (w.data[0], w.data[1] + w.stride * offset)
    v.size = n
    v.stride = stride * w.stride
    v.block = w.block
    v.owner = 0
    return v

def gsl_vector_free(v):
    if not v is not None:
        return
    if v.owner:
        gsl_block_free(v.block)

def gsl_vector_set_all(v, x):
    data = v.data
    n = v.size
    stride = v.stride
    for i in range(n):
        data[0][data[1] + i * stride] = x

def gsl_vector_set_zero(v):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0.0
    for i in range(n):
        data[0][data[1] + i * stride] = zero

def gsl_vector_set_basis(v, i):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0.0
    one = 1.0
    if i >= n:
        gsl_error('index out of range', 4)
        return 4
    for k in range(n):
        data[0][data[1] + k * stride] = zero
    data[0][data[1] + i * stride] = one
    return 0

def gsl_vector_uint_alloc(n):
    v = gsl_vector_uint()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    block = gsl_block_uint_alloc(n)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    v.data = block.data
    v.size = n
    v.stride = 1
    v.block = block
    v.owner = 1
    return v

def gsl_vector_uint_calloc(n):
    v = gsl_vector_uint_alloc(n)
    if v is None:
        return None
    _fill(v.data, n, 0)
    for i in range(n):
        v.data[0][v.data[1] + i] = 0
    return v

def gsl_vector_uint_alloc_from_block(block, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if block.size <= offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_uint()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (block.data[0], block.data[1] + offset)
    v.size = n
    v.stride = stride
    v.block = block
    v.owner = 0
    return v

def gsl_vector_uint_alloc_from_vector(w, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= w.size:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_uint()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (w.data[0], w.data[1] + w.stride * offset)
    v.size = n
    v.stride = stride * w.stride
    v.block = w.block
    v.owner = 0
    return v

def gsl_vector_uint_free(v):
    if not v is not None:
        return
    if v.owner:
        gsl_block_uint_free(v.block)

def gsl_vector_uint_set_all(v, x):
    data = v.data
    n = v.size
    stride = v.stride
    for i in range(n):
        data[0][data[1] + i * stride] = x

def gsl_vector_uint_set_zero(v):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0
    for i in range(n):
        data[0][data[1] + i * stride] = zero

def gsl_vector_uint_set_basis(v, i):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0
    one = 1
    if i >= n:
        gsl_error('index out of range', 4)
        return 4
    for k in range(n):
        data[0][data[1] + k * stride] = zero
    data[0][data[1] + i * stride] = one
    return 0

def gsl_vector_int_alloc(n):
    v = gsl_vector_int()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    block = gsl_block_int_alloc(n)
    if block is None:
        gsl_error('failed to allocate space for block', 8)
        return None
    v.data = block.data
    v.size = n
    v.stride = 1
    v.block = block
    v.owner = 1
    return v

def gsl_vector_int_calloc(n):
    v = gsl_vector_int_alloc(n)
    if v is None:
        return None
    _fill(v.data, n, 0)
    for i in range(n):
        v.data[0][v.data[1] + i] = 0
    return v

def gsl_vector_int_alloc_from_block(block, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if block.size <= offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_int()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (block.data[0], block.data[1] + offset)
    v.size = n
    v.stride = stride
    v.block = block
    v.owner = 0
    return v

def gsl_vector_int_alloc_from_vector(w, offset, n, stride):
    if stride == 0:
        gsl_error('stride must be positive integer', 4)
        return None
    if offset + (n - 1 & 18446744073709551615 if n > 0 else 0) * stride >= w.size:
        gsl_error('vector would extend past end of block', 4)
        return None
    v = gsl_vector_int()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (w.data[0], w.data[1] + w.stride * offset)
    v.size = n
    v.stride = stride * w.stride
    v.block = w.block
    v.owner = 0
    return v

def gsl_vector_int_free(v):
    if not v is not None:
        return
    if v.owner:
        gsl_block_int_free(v.block)

def gsl_vector_int_set_all(v, x):
    data = v.data
    n = v.size
    stride = v.stride
    for i in range(n):
        data[0][data[1] + i * stride] = x

def gsl_vector_int_set_zero(v):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0
    for i in range(n):
        data[0][data[1] + i * stride] = zero

def gsl_vector_int_set_basis(v, i):
    data = v.data
    n = v.size
    stride = v.stride
    zero = 0
    one = 1
    if i >= n:
        gsl_error('index out of range', 4)
        return 4
    for k in range(n):
        data[0][data[1] + k * stride] = zero
    data[0][data[1] + i * stride] = one
    return 0
from ..block.init import gsl_block_alloc, gsl_block_complex_alloc, gsl_block_complex_free, gsl_block_free, gsl_block_int_alloc, gsl_block_int_free, gsl_block_uint_alloc, gsl_block_uint_free
from .._err import gsl_error
