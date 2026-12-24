"""Translated from permutation/canonical.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2002 Nicolas Darnis
Modified for GSL by Brian Gough.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_permutation_linear_to_canonical(q, p):
    n = p.size
    t = n
    pp = p.data
    pp_b, pp_o = pp or _N
    qq = q.data
    qq_b, qq_o = qq or _N
    if q.size != p.size:
        gsl_error('size of q does not match size of p', 4)
        return 4
    for i in range(n):
        k = pp_b[pp_o + i]
        s = 1
        while k > i:
            k = pp_b[pp_o + k]
            s += 1
        if k < i:
            continue
        t = t - s & 18446744073709551615
        qq_b[qq_o + t] = i
        k = pp_b[pp_o + i]
        s = 1
        while k > i:
            qq_b[qq_o + (t + s)] = k
            k = pp_b[pp_o + k]
            s += 1
        if t == 0:
            break
    return 0

def gsl_permutation_canonical_to_linear(p, q):
    n = p.size
    pp = p.data
    pp_b, pp_o = pp or _N
    qq = q.data
    qq_b, qq_o = qq or _N
    if q.size != p.size:
        gsl_error('size of q does not match size of p', 4)
        return 4
    for i in range(n):
        pp_b[pp_o + i] = i
    k = qq_b[qq_o]
    first = pp_b[pp_o + k]
    for i in range(1, n):
        kk = qq_b[qq_o + i]
        if kk > first:
            pp_b[pp_o + k] = pp_b[pp_o + kk]
            k = kk
        else:
            pp_b[pp_o + k] = first
            k = kk
            first = pp_b[pp_o + kk]
    pp_b[pp_o + k] = first
    return 0

def gsl_permutation_inversions(p):
    count = 0
    size = p.size
    for i in range(size - 1 & 18446744073709551615):
        for j in range(i + 1, size):
            if p.data[0][p.data[1] + i] > p.data[0][p.data[1] + j]:
                count += 1
    return count

def gsl_permutation_linear_cycles(p):
    count = 0
    size = p.size
    for i in range(size):
        k = p.data[0][p.data[1] + i]
        while k > i:
            k = p.data[0][p.data[1] + k]
        if k < i:
            continue
        count += 1
    return count

def gsl_permutation_canonical_cycles(p):
    count = 1
    min_ = p.data[0][p.data[1]]
    for i in range(p.size):
        if p.data[0][p.data[1] + i] < min_:
            min_ = p.data[0][p.data[1] + i]
            count += 1
    return count
from .._err import gsl_error
