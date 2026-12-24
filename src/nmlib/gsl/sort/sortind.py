"""Translated from sort/sortind.c of the GNU Scientific Library 2.9.
Copyright (C) 1999  Thomas Walter
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cptr

def downheap(p, data, size, N, k, compare):
    p_b, p_o = p or _N
    pki = p_b[p_o + k]
    while k <= N // 2:
        j = 2 * k
        if j < N and compare(_cptr(data, size * p_b[p_o + j]), _cptr(data, size * p_b[p_o + (j + 1)])) < 0:
            j += 1
        if compare(_cptr(data, size * pki), _cptr(data, size * p_b[p_o + j])) >= 0:
            break
        p_b[p_o + k] = p_b[p_o + j]
        k = j
    p_b[p_o + k] = pki

def gsl_heapsort_index(p, data, count, size, compare):
    p_b, p_o = p or _N
    size = size + 7 & -8
    if count == 0:
        return 0
    for i in range(count):
        p_b[p_o + i] = i
    N = count - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        downheap(p, data, size, N, k, compare)
        if not k > 0:
            break
    while N > 0:
        tmp = p_b[p_o]
        p_b[p_o] = p_b[p_o + N]
        p_b[p_o + N] = tmp
        N = N - 1 & 18446744073709551615
        downheap(p, data, size, N, 0, compare)
    return 0
