"""Translated from wavelet/dwt.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def binary_logn(n):
    logn = 0
    k = 1
    while k < n:
        k = k * 2
        logn += 1
    ntest = 1 << logn & 18446744073709551615
    if n != ntest:
        return -1
    return logn

def dwt_step(w, a, stride, n, dir, work):
    a_b, a_o = a or _N
    for i in range(work.n):
        work.scratch[0][work.scratch[1] + i] = 0.0
    nmod = w.nc * n
    nmod = nmod - w.offset & 18446744073709551615
    n1 = n - 1 & 18446744073709551615
    nh = n >> 1
    if dir == 1:
        ii = 0
        i = 0
        while i < n:
            h = 0.0
            g = 0.0
            ni = i + nmod
            for k in range(w.nc):
                jf = n1 & ni + k
                h += w.h1[0][w.h1[1] + k] * a_b[a_o + stride * jf]
                g += w.g1[0][w.g1[1] + k] * a_b[a_o + stride * jf]
            work.scratch[0][work.scratch[1] + ii] += h
            work.scratch[0][work.scratch[1] + (ii + nh)] += g
            i = i + 2
            ii += 1
    else:
        ii = 0
        i = 0
        while i < n:
            ai = a_b[a_o + stride * ii]
            ai1 = a_b[a_o + stride * (ii + nh)]
            ni = i + nmod
            for k in range(w.nc):
                jf = n1 & ni + k
                work.scratch[0][work.scratch[1] + jf] += w.h2[0][w.h2[1] + k] * ai + w.g2[0][w.g2[1] + k] * ai1
            i = i + 2
            ii += 1
    for i in range(n):
        a_b[a_o + stride * i] = work.scratch[0][work.scratch[1] + i]

def gsl_wavelet_transform(w, data, stride, n, dir, work):
    if work.n < n:
        gsl_error('not enough workspace provided', 4)
        return 4
    if binary_logn(n) == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    if n < 2:
        return 0
    if dir == 1:
        i = n
        while i >= 2:
            dwt_step(w, data, stride, i, dir, work)
            i = i >> 1
    else:
        i = 2
        while i <= n:
            dwt_step(w, data, stride, i, dir, work)
            i = i << 1 & 18446744073709551615
    return 0

def gsl_wavelet_transform_forward(w, data, stride, n, work):
    return gsl_wavelet_transform(w, data, stride, n, 1, work)

def gsl_wavelet_transform_inverse(w, data, stride, n, work):
    return gsl_wavelet_transform(w, data, stride, n, -1, work)

def gsl_wavelet2d_transform(w, data, tda, size1, size2, dir, work):
    data_b, data_o = data or _N
    if size1 != size2:
        gsl_error('2d dwt works only with square matrix', 4)
        return 4
    if work.n < size1:
        gsl_error('not enough workspace provided', 4)
        return 4
    if binary_logn(size1) == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    if size1 < 2:
        return 0
    if dir == 1:
        for i in range(size1):
            gsl_wavelet_transform(w, (data_b, data_o + tda * i), 1, size1, dir, work)
        for i in range(size2):
            gsl_wavelet_transform(w, (data_b, data_o + i), tda, size2, dir, work)
    else:
        for i in range(size2):
            gsl_wavelet_transform(w, (data_b, data_o + i), tda, size2, dir, work)
        for i in range(size1):
            gsl_wavelet_transform(w, (data_b, data_o + tda * i), 1, size1, dir, work)
    return 0

def gsl_wavelet2d_nstransform(w, data, tda, size1, size2, dir, work):
    data_b, data_o = data or _N
    if size1 != size2:
        gsl_error('2d dwt works only with square matrix', 4)
        return 4
    if work.n < size1:
        gsl_error('not enough workspace provided', 4)
        return 4
    if binary_logn(size1) == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    if size1 < 2:
        return 0
    if dir == 1:
        i = size1
        while i >= 2:
            for j in range(i):
                dwt_step(w, (data_b, data_o + tda * j), 1, i, dir, work)
            for j in range(i):
                dwt_step(w, (data_b, data_o + j), tda, i, dir, work)
            i = i >> 1
    else:
        i = 2
        while i <= size1:
            for j in range(i):
                dwt_step(w, (data_b, data_o + j), tda, i, dir, work)
            for j in range(i):
                dwt_step(w, (data_b, data_o + tda * j), 1, i, dir, work)
            i = i << 1 & 18446744073709551615
    return 0

def gsl_wavelet2d_transform_forward(w, data, tda, size1, size2, work):
    return gsl_wavelet2d_transform(w, data, tda, size1, size2, 1, work)

def gsl_wavelet2d_transform_inverse(w, data, tda, size1, size2, work):
    return gsl_wavelet2d_transform(w, data, tda, size1, size2, -1, work)

def gsl_wavelet2d_nstransform_forward(w, data, tda, size1, size2, work):
    return gsl_wavelet2d_nstransform(w, data, tda, size1, size2, 1, work)

def gsl_wavelet2d_nstransform_inverse(w, data, tda, size1, size2, work):
    return gsl_wavelet2d_nstransform(w, data, tda, size1, size2, -1, work)

def gsl_wavelet2d_transform_matrix(w, a, dir, work):
    return gsl_wavelet2d_transform(w, a.data, a.tda, a.size1, a.size2, dir, work)

def gsl_wavelet2d_transform_matrix_forward(w, a, work):
    return gsl_wavelet2d_transform(w, a.data, a.tda, a.size1, a.size2, 1, work)

def gsl_wavelet2d_transform_matrix_inverse(w, a, work):
    return gsl_wavelet2d_transform(w, a.data, a.tda, a.size1, a.size2, -1, work)

def gsl_wavelet2d_nstransform_matrix(w, a, dir, work):
    return gsl_wavelet2d_nstransform(w, a.data, a.tda, a.size1, a.size2, dir, work)

def gsl_wavelet2d_nstransform_matrix_forward(w, a, work):
    return gsl_wavelet2d_nstransform(w, a.data, a.tda, a.size1, a.size2, 1, work)

def gsl_wavelet2d_nstransform_matrix_inverse(w, a, work):
    return gsl_wavelet2d_nstransform(w, a.data, a.tda, a.size1, a.size2, -1, work)
from .._err import gsl_error
