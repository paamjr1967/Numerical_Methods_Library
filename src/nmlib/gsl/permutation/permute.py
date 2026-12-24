"""Translated from permutation/permute.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_permute_complex(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0.0] * 2
        for a in range(2):
            t[a] = data_b[data_o + (i * stride * 2 + a)]
        while pk != i:
            for a in range(2):
                r1 = data_b[data_o + (pk * stride * 2 + a)]
                data_b[data_o + (k * stride * 2 + a)] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(2):
            data_b[data_o + (k * stride * 2 + a)] = t[a]
    return 0

def gsl_permute_complex_inverse(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0.0] * 2
        for a in range(2):
            t[a] = data_b[data_o + (k * stride * 2 + a)]
        while pk != i:
            for a in range(2):
                r1 = data_b[data_o + (pk * stride * 2 + a)]
                data_b[data_o + (pk * stride * 2 + a)] = t[a]
                t[a] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(2):
            data_b[data_o + (pk * stride * 2 + a)] = t[a]
    return 0

def gsl_permute_vector_complex(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute_complex(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_vector_complex_inverse(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute_complex_inverse(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_matrix_complex(p, A):
    if A.size2 != p.size:
        gsl_error('matrix columns and permutation must be the same length', 19)
        return 19
    else:
        for i in range(A.size1):
            r = gsl_matrix_complex_row(A, i)
            gsl_permute_vector_complex(p, r.vector)
        return 0

def gsl_permute(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0.0] * 1
        for a in range(1):
            t[a] = data_b[data_o + (i * stride + a)]
        while pk != i:
            for a in range(1):
                r1 = data_b[data_o + (pk * stride + a)]
                data_b[data_o + (k * stride + a)] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(1):
            data_b[data_o + (k * stride + a)] = t[a]
    return 0

def gsl_permute_inverse(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0.0] * 1
        for a in range(1):
            t[a] = data_b[data_o + (k * stride + a)]
        while pk != i:
            for a in range(1):
                r1 = data_b[data_o + (pk * stride + a)]
                data_b[data_o + (pk * stride + a)] = t[a]
                t[a] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(1):
            data_b[data_o + (pk * stride + a)] = t[a]
    return 0

def gsl_permute_vector(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_vector_inverse(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute_inverse(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_matrix(p, A):
    if A.size2 != p.size:
        gsl_error('matrix columns and permutation must be the same length', 19)
        return 19
    else:
        for i in range(A.size1):
            r = gsl_matrix_row(A, i)
            gsl_permute_vector(p, r.vector)
        return 0

def gsl_permute_int(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0] * 1
        for a in range(1):
            t[a] = data_b[data_o + (i * stride + a)]
        while pk != i:
            for a in range(1):
                r1 = data_b[data_o + (pk * stride + a)]
                data_b[data_o + (k * stride + a)] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(1):
            data_b[data_o + (k * stride + a)] = t[a]
    return 0

def gsl_permute_int_inverse(p, data, stride, n):
    p_b, p_o = p or _N
    data_b, data_o = data or _N
    for i in range(n):
        k = p_b[p_o + i]
        while k > i:
            k = p_b[p_o + k]
        if k < i:
            continue
        pk = p_b[p_o + k]
        if pk == i:
            continue
        t = [0] * 1
        for a in range(1):
            t[a] = data_b[data_o + (k * stride + a)]
        while pk != i:
            for a in range(1):
                r1 = data_b[data_o + (pk * stride + a)]
                data_b[data_o + (pk * stride + a)] = t[a]
                t[a] = r1
            k = pk
            pk = p_b[p_o + k]
        for a in range(1):
            data_b[data_o + (pk * stride + a)] = t[a]
    return 0

def gsl_permute_vector_int(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute_int(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_vector_int_inverse(p, v):
    if v.size != p.size:
        gsl_error('vector and permutation must be the same length', 19)
        return 19
    gsl_permute_int_inverse(p.data, v.data, v.stride, v.size)
    return 0

def gsl_permute_matrix_int(p, A):
    if A.size2 != p.size:
        gsl_error('matrix columns and permutation must be the same length', 19)
        return 19
    else:
        for i in range(A.size1):
            r = gsl_matrix_int_row(A, i)
            gsl_permute_vector_int(p, r.vector)
        return 0
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_complex_row, gsl_matrix_int_row, gsl_matrix_row
