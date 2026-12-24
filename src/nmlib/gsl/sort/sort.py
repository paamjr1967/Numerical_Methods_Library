"""Translated from sort/sort.c of the GNU Scientific Library 2.9.
Copyright (C) 1999  Thomas Walter
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _cptr

def swap(base, size, i, j):
    c = size // 8
    if i != j:
        b, o = base
        i = o + i * c
        j = o + j * c
        b[i:i + c], b[j:j + c] = (b[j:j + c], b[i:i + c])

def downheap(data, size, N, k, compare):
    while k <= N // 2:
        j = 2 * k
        if j < N and compare(_cptr(data, size * j), _cptr(data, size * (j + 1))) < 0:
            j += 1
        if compare(_cptr(data, size * k), _cptr(data, size * j)) < 0:
            swap(data, size, j, k)
        else:
            break
        k = j

def gsl_heapsort(data, count, size, compare):
    size = size + 7 & -8
    if count == 0:
        return
    N = count - 1 & 18446744073709551615
    k = N // 2
    k += 1
    while True:
        k = k - 1 & 18446744073709551615
        downheap(data, size, N, k, compare)
        if not k > 0:
            break
    while N > 0:
        swap(data, size, 0, N)
        N = N - 1 & 18446744073709551615
        downheap(data, size, N, 0, compare)
