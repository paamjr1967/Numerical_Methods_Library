"""Translated from vector/copy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_vector_complex_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    gsl_blas_zcopy(src, dest)
    return 0

def gsl_vector_complex_conj_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    src_stride = src.stride
    dest_stride = dest.stride
    for j in range(src_size):
        e1 = 2 * j * dest_stride
        e2 = 2 * j * src_stride
        dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
        dest.data[0][dest.data[1] + (e1 + 1)] = -src.data[0][src.data[1] + (e2 + 1)]
    return 0

def gsl_vector_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    gsl_blas_dcopy(src, dest)
    return 0

def gsl_vector_uint_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    src_stride = src.stride
    dest_stride = dest.stride
    for j in range(src_size):
        for k in range(1):
            dest.data[0][dest.data[1] + (dest_stride * j + k)] = src.data[0][src.data[1] + (src_stride * j + k)]
    return 0

def gsl_vector_int_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    src_stride = src.stride
    dest_stride = dest.stride
    for j in range(src_size):
        for k in range(1):
            dest.data[0][dest.data[1] + (dest_stride * j + k)] = src.data[0][src.data[1] + (src_stride * j + k)]
    return 0
from ..blas.blas import gsl_blas_dcopy, gsl_blas_zcopy
from .._err import gsl_error
