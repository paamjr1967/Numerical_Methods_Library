"""Translated from permutation/permutation.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_permutation_size(p):
    return p.size

def gsl_permutation_data(p):
    return p.data

def gsl_permutation_swap(p, i, j):
    size = p.size
    if i >= size:
        gsl_error('first index is out of range', 4)
        return 4
    if j >= size:
        gsl_error('second index is out of range', 4)
        return 4
    if i != j:
        tmp = p.data[0][p.data[1] + i]
        p.data[0][p.data[1] + i] = p.data[0][p.data[1] + j]
        p.data[0][p.data[1] + j] = tmp
    return 0

def gsl_permutation_valid(p):
    size = p.size
    for i in range(size):
        if p.data[0][p.data[1] + i] >= size:
            gsl_error('permutation index outside range', -1)
            return -1
        for j in range(i):
            if p.data[0][p.data[1] + i] == p.data[0][p.data[1] + j]:
                gsl_error('duplicate permutation index', -1)
                return -1
    return 0

def gsl_permutation_reverse(p):
    size = p.size
    for i in range(size // 2):
        j = size - i - 1 & 18446744073709551615
        tmp = p.data[0][p.data[1] + i]
        p.data[0][p.data[1] + i] = p.data[0][p.data[1] + j]
        p.data[0][p.data[1] + j] = tmp

def gsl_permutation_inverse(inv, p):
    size = p.size
    if inv.size != size:
        gsl_error('permutation lengths are not equal', 19)
        return 19
    for i in range(size):
        inv.data[0][inv.data[1] + p.data[0][p.data[1] + i]] = i
    return 0

def gsl_permutation_next(p):
    size = p.size
    if size < 2:
        return -1
    i = size - 2 & 18446744073709551615
    while p.data[0][p.data[1] + i] > p.data[0][p.data[1] + (i + 1)] and i != 0:
        i = i - 1 & 18446744073709551615
    if i == 0 and p.data[0][p.data[1]] > p.data[0][p.data[1] + 1]:
        return -1
    k = size - 1 & 18446744073709551615
    while p.data[0][p.data[1] + k] < p.data[0][p.data[1] + i]:
        k = k - 1 & 18446744073709551615
    tmp = p.data[0][p.data[1] + i]
    p.data[0][p.data[1] + i] = p.data[0][p.data[1] + k]
    p.data[0][p.data[1] + k] = tmp
    for j in range(i + 1, (size + i) // 2 + 1):
        tmp = p.data[0][p.data[1] + j]
        p.data[0][p.data[1] + j] = p.data[0][p.data[1] + (size + i - j)]
        p.data[0][p.data[1] + (size + i - j)] = tmp
    return 0

def gsl_permutation_prev(p):
    size = p.size
    if size < 2:
        return -1
    i = size - 2 & 18446744073709551615
    while p.data[0][p.data[1] + i] < p.data[0][p.data[1] + (i + 1)] and i != 0:
        i = i - 1 & 18446744073709551615
    if i == 0 and p.data[0][p.data[1]] < p.data[0][p.data[1] + 1]:
        return -1
    k = size - 1 & 18446744073709551615
    while p.data[0][p.data[1] + k] > p.data[0][p.data[1] + i]:
        k = k - 1 & 18446744073709551615
    tmp = p.data[0][p.data[1] + i]
    p.data[0][p.data[1] + i] = p.data[0][p.data[1] + k]
    p.data[0][p.data[1] + k] = tmp
    for j in range(i + 1, (size + i) // 2 + 1):
        tmp = p.data[0][p.data[1] + j]
        p.data[0][p.data[1] + j] = p.data[0][p.data[1] + (size + i - j)]
        p.data[0][p.data[1] + (size + i - j)] = tmp
    return 0

def gsl_permutation_mul(p, pa, pb):
    size = p.size
    if pa.size != size:
        gsl_error('size of result does not match size of pa', 4)
        return 4
    if pb.size != size:
        gsl_error('size of result does not match size of pb', 4)
        return 4
    for i in range(size):
        p.data[0][p.data[1] + i] = pb.data[0][pb.data[1] + pa.data[0][pa.data[1] + i]]
    return 0

def gsl_permutation_memcpy(dest, src):
    src_size = src.size
    dest_size = dest.size
    if src_size != dest_size:
        gsl_error('permutation lengths are not equal', 19)
        return 19
    for j in range(src_size):
        dest.data[0][dest.data[1] + j] = src.data[0][src.data[1] + j]
    return 0
from .._err import gsl_error
