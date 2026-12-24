"""Translated from vector/oper.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot, _idiv

def gsl_vector_complex_add(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + 2 * i * stride_a] += b.data[0][b.data[1] + 2 * i * stride_b]
            a.data[0][a.data[1] + (2 * i * stride_a + 1)] += b.data[0][b.data[1] + (2 * i * stride_b + 1)]
        return 0

def gsl_vector_complex_sub(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + 2 * i * stride_a] -= b.data[0][b.data[1] + 2 * i * stride_b]
            a.data[0][a.data[1] + (2 * i * stride_a + 1)] -= b.data[0][b.data[1] + (2 * i * stride_b + 1)]
        return 0

def gsl_vector_complex_mul(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            ar = a.data[0][a.data[1] + 2 * i * stride_a]
            ai = a.data[0][a.data[1] + (2 * i * stride_a + 1)]
            br = b.data[0][b.data[1] + 2 * i * stride_b]
            bi = b.data[0][b.data[1] + (2 * i * stride_b + 1)]
            a.data[0][a.data[1] + 2 * i * stride_a] = ar * br - ai * bi
            a.data[0][a.data[1] + (2 * i * stride_a + 1)] = ar * bi + ai * br
        return 0

def gsl_vector_complex_div(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            ar = a.data[0][a.data[1] + 2 * i * stride_a]
            ai = a.data[0][a.data[1] + (2 * i * stride_a + 1)]
            br = b.data[0][b.data[1] + 2 * i * stride_b]
            bi = b.data[0][b.data[1] + (2 * i * stride_b + 1)]
            s = _fdiv(1.0, _hypot(br, bi))
            sbr = s * br
            sbi = s * bi
            a.data[0][a.data[1] + 2 * i * stride_a] = (ar * sbr + ai * sbi) * s
            a.data[0][a.data[1] + (2 * i * stride_a + 1)] = (ai * sbr - ar * sbi) * s
        return 0

def gsl_vector_complex_div_real(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for j in range(N):
            bj = b.data[0][b.data[1] + j * stride_b]
            a.data[0][a.data[1] + 2 * j * stride_a] = a.data[0][a.data[1] + 2 * j * stride_a] / bj if bj else _fdiv(a.data[0][a.data[1] + 2 * j * stride_a], bj)
            a.data[0][a.data[1] + (2 * j * stride_a + 1)] = a.data[0][a.data[1] + (2 * j * stride_a + 1)] / bj if bj else _fdiv(a.data[0][a.data[1] + (2 * j * stride_a + 1)], bj)
        return 0

def gsl_vector_complex_scale(a, x):
    gsl_blas_zscal(x, a)
    return 0

def gsl_vector_complex_add_constant(a, x):
    N = a.size
    stride = a.stride
    xr = x[0]
    xi = x[1]
    for i in range(N):
        a.data[0][a.data[1] + 2 * i * stride] += xr
        a.data[0][a.data[1] + (2 * i * stride + 1)] += xi
    return 0

def gsl_vector_complex_conjugate(a):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + (2 * i * stride + 1)] = -a.data[0][a.data[1] + (2 * i * stride + 1)]
    return 0

def gsl_vector_complex_axpby(alpha, x, beta, y):
    x_size = x.size
    if x_size != y.size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    elif beta[0] == 0.0 and beta[1] == 0.0:
        x_stride = x.stride
        y_stride = y.stride
        ar = alpha[0]
        ai = alpha[1]
        for j in range(x_size):
            xr = x.data[0][x.data[1] + 2 * j * x_stride]
            xi = x.data[0][x.data[1] + (2 * j * x_stride + 1)]
            y.data[0][y.data[1] + 2 * j * y_stride] = ar * xr - ai * xi
            y.data[0][y.data[1] + (2 * j * y_stride + 1)] = ai * xr + ar * xi
        return 0
    else:
        x_stride = x.stride
        y_stride = y.stride
        ar = alpha[0]
        ai = alpha[1]
        br = beta[0]
        bi = beta[1]
        for j in range(x_size):
            xr = x.data[0][x.data[1] + 2 * j * x_stride]
            xi = x.data[0][x.data[1] + (2 * j * x_stride + 1)]
            yr = y.data[0][y.data[1] + 2 * j * y_stride]
            yi = y.data[0][y.data[1] + (2 * j * y_stride + 1)]
            y.data[0][y.data[1] + 2 * j * y_stride] = ar * xr - ai * xi + br * yr - bi * yi
            y.data[0][y.data[1] + (2 * j * y_stride + 1)] = ai * xr + ar * xi + bi * yr + br * yi
        return 0

def gsl_vector_add(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] += b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_sub(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] -= b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_mul(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] *= b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_div(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = _fdiv(a.data[0][a.data[1] + i * stride_a], b.data[0][b.data[1] + i * stride_b])
        return 0

def gsl_vector_scale(a, x):
    gsl_blas_dscal(x, a)
    return 0

def gsl_vector_add_constant(a, x):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + i * stride] += x
    return 0

def gsl_vector_axpby(alpha, x, beta, y):
    x_size = x.size
    if x_size != y.size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    elif beta == 0.0:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j]
        return 0
    else:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j] + beta * y.data[0][y.data[1] + y_stride * j]
        return 0

def gsl_vector_sum(a):
    N = a.size
    stride = a.stride
    sum = 0.0
    for i in range(N):
        sum += a.data[0][a.data[1] + i * stride]
    return sum

def gsl_vector_uint_add(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = a.data[0][a.data[1] + i * stride_a] + b.data[0][b.data[1] + i * stride_b] & 4294967295
        return 0

def gsl_vector_uint_sub(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = a.data[0][a.data[1] + i * stride_a] - b.data[0][b.data[1] + i * stride_b] & 4294967295
        return 0

def gsl_vector_uint_mul(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = a.data[0][a.data[1] + i * stride_a] * b.data[0][b.data[1] + i * stride_b] & 4294967295
        return 0

def gsl_vector_uint_div(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = a.data[0][a.data[1] + i * stride_a] // b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_uint_scale(a, x):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + i * stride] = a.data[0][a.data[1] + i * stride] * x & 4294967295
    return 0

def gsl_vector_uint_add_constant(a, x):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + i * stride] = a.data[0][a.data[1] + i * stride] + x & 4294967295
    return 0

def gsl_vector_uint_axpby(alpha, x, beta, y):
    x_size = x.size
    if x_size != y.size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    elif beta == 0:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j] & 4294967295
        return 0
    else:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j] + beta * y.data[0][y.data[1] + y_stride * j] & 4294967295
        return 0

def gsl_vector_uint_sum(a):
    N = a.size
    stride = a.stride
    sum = 0
    for i in range(N):
        sum = sum + a.data[0][a.data[1] + i * stride] & 4294967295
    return sum

def gsl_vector_int_add(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] += b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_int_sub(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] -= b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_int_mul(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] *= b.data[0][b.data[1] + i * stride_b]
        return 0

def gsl_vector_int_div(a, b):
    N = a.size
    if b.size != N:
        gsl_error('vectors must have same length', 19)
        return 19
    else:
        stride_a = a.stride
        stride_b = b.stride
        for i in range(N):
            a.data[0][a.data[1] + i * stride_a] = _idiv(a.data[0][a.data[1] + i * stride_a], b.data[0][b.data[1] + i * stride_b])
        return 0

def gsl_vector_int_scale(a, x):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + i * stride] *= x
    return 0

def gsl_vector_int_add_constant(a, x):
    N = a.size
    stride = a.stride
    for i in range(N):
        a.data[0][a.data[1] + i * stride] += x
    return 0

def gsl_vector_int_axpby(alpha, x, beta, y):
    x_size = x.size
    if x_size != y.size:
        gsl_error('vector lengths are not equal', 19)
        return 19
    elif beta == 0:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j]
        return 0
    else:
        x_stride = x.stride
        y_stride = y.stride
        for j in range(x_size):
            y.data[0][y.data[1] + y_stride * j] = alpha * x.data[0][x.data[1] + x_stride * j] + beta * y.data[0][y.data[1] + y_stride * j]
        return 0

def gsl_vector_int_sum(a):
    N = a.size
    stride = a.stride
    sum = 0
    for i in range(N):
        sum += a.data[0][a.data[1] + i * stride]
    return sum
from ..blas.blas import gsl_blas_dscal, gsl_blas_zscal
from .._err import gsl_error
