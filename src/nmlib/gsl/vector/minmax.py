"""Translated from vector/minmax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _isnan

def gsl_vector_max(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
        if _isnan(x):
            return x
    return max_

def gsl_vector_min(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
        if _isnan(x):
            return x
    return min_

def gsl_vector_minmax(v, min_out, max_out):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
        if x > max_:
            max_ = x
        if _isnan(x):
            min_ = x
            max_ = x
            break
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_vector_max_index(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    imax = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
            imax = i
        if _isnan(x):
            return i
    return imax

def gsl_vector_min_index(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    imin = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
        if _isnan(x):
            return i
    return imin

def gsl_vector_minmax_index(v, imin_out, imax_out):
    N = v.size
    stride = v.stride
    imin = 0
    imax = 0
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
        if x > max_:
            max_ = x
            imax = i
        if _isnan(x):
            imin = i
            imax = i
            break
    imin_out[0][imin_out[1]] = imin
    imax_out[0][imax_out[1]] = imax

def gsl_vector_uint_max(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
    return max_

def gsl_vector_uint_min(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
    return min_

def gsl_vector_uint_minmax(v, min_out, max_out):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
        if x > max_:
            max_ = x
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_vector_uint_max_index(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    imax = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
            imax = i
    return imax

def gsl_vector_uint_min_index(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    imin = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
    return imin

def gsl_vector_uint_minmax_index(v, imin_out, imax_out):
    N = v.size
    stride = v.stride
    imin = 0
    imax = 0
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
        if x > max_:
            max_ = x
            imax = i
    imin_out[0][imin_out[1]] = imin
    imax_out[0][imax_out[1]] = imax

def gsl_vector_int_max(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
    return max_

def gsl_vector_int_min(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
    return min_

def gsl_vector_int_minmax(v, min_out, max_out):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
        if x > max_:
            max_ = x
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_vector_int_max_index(v):
    N = v.size
    stride = v.stride
    max_ = v.data[0][v.data[1] + 0 * stride]
    imax = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x > max_:
            max_ = x
            imax = i
    return imax

def gsl_vector_int_min_index(v):
    N = v.size
    stride = v.stride
    min_ = v.data[0][v.data[1] + 0 * stride]
    imin = 0
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
    return imin

def gsl_vector_int_minmax_index(v, imin_out, imax_out):
    N = v.size
    stride = v.stride
    imin = 0
    imax = 0
    max_ = v.data[0][v.data[1] + 0 * stride]
    min_ = v.data[0][v.data[1] + 0 * stride]
    for i in range(N):
        x = v.data[0][v.data[1] + i * stride]
        if x < min_:
            min_ = x
            imin = i
        if x > max_:
            max_ = x
            imax = i
    imin_out[0][imin_out[1]] = imin
    imax_out[0][imax_out[1]] = imax
