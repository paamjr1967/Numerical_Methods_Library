"""Translated from block/init.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fill
from .._types import gsl_block_complex_struct, gsl_block_int_struct, gsl_block_struct, gsl_block_uint_struct

def gsl_block_complex_alloc(n):
    b = gsl_block_complex_struct()
    if b is None:
        gsl_error('failed to allocate space for block struct', 8)
        return None
    b.data = ([0.0] * (2 * n), 0)
    if b.data is None and n > 0:
        gsl_error('failed to allocate space for block data', 8)
        return None
    b.size = n
    return b

def gsl_block_complex_calloc(n):
    b = gsl_block_complex_alloc(n)
    if b is None:
        return None
    _fill(b.data, 2 * n, 0.0)
    for i in range(2 * n):
        b.data[0][b.data[1] + i] = 0.0
    return b

def gsl_block_complex_free(b):
    if not b is not None:
        return

def gsl_block_alloc(n):
    b = gsl_block_struct()
    if b is None:
        gsl_error('failed to allocate space for block struct', 8)
        return None
    b.data = ([0.0] * n, 0)
    if b.data is None and n > 0:
        gsl_error('failed to allocate space for block data', 8)
        return None
    b.size = n
    return b

def gsl_block_calloc(n):
    b = gsl_block_alloc(n)
    if b is None:
        return None
    _fill(b.data, n, 0.0)
    for i in range(n):
        b.data[0][b.data[1] + i] = 0.0
    return b

def gsl_block_free(b):
    if not b is not None:
        return

def gsl_block_uint_alloc(n):
    b = gsl_block_uint_struct()
    if b is None:
        gsl_error('failed to allocate space for block struct', 8)
        return None
    b.data = ([0] * n, 0)
    if b.data is None and n > 0:
        gsl_error('failed to allocate space for block data', 8)
        return None
    b.size = n
    return b

def gsl_block_uint_calloc(n):
    b = gsl_block_uint_alloc(n)
    if b is None:
        return None
    _fill(b.data, n, 0)
    for i in range(n):
        b.data[0][b.data[1] + i] = 0
    return b

def gsl_block_uint_free(b):
    if not b is not None:
        return

def gsl_block_int_alloc(n):
    b = gsl_block_int_struct()
    if b is None:
        gsl_error('failed to allocate space for block struct', 8)
        return None
    b.data = ([0] * n, 0)
    if b.data is None and n > 0:
        gsl_error('failed to allocate space for block data', 8)
        return None
    b.size = n
    return b

def gsl_block_int_calloc(n):
    b = gsl_block_int_alloc(n)
    if b is None:
        return None
    _fill(b.data, n, 0)
    for i in range(n):
        b.data[0][b.data[1] + i] = 0
    return b

def gsl_block_int_free(b):
    if not b is not None:
        return
from .._err import gsl_error
