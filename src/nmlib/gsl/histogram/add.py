"""Translated from histogram/add.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _int

def find(n, range_, x, i):
    range__b, range__o = range_ or _N
    if x < range__b[range__o]:
        return -1
    if x >= range__b[range__o + n]:
        return 1
    u = _fdiv(x - range__b[range__o], range__b[range__o + n] - range__b[range__o])
    i_linear = _int(u * n)
    if x >= range__b[range__o + i_linear] and x < range__b[range__o + (i_linear + 1)]:
        i[0][i[1]] = i_linear
        return 0
    upper = n
    lower = 0
    while upper - lower & 18446744073709551615 > 1:
        mid = (upper + lower) // 2
        if x >= range__b[range__o + mid]:
            lower = mid
        else:
            upper = mid
    i[0][i[1]] = lower
    if x < range__b[range__o + lower] or x >= range__b[range__o + (lower + 1)]:
        gsl_error('x not found in range', 7)
        return 7
    return 0

def gsl_histogram_increment(h, x):
    status = gsl_histogram_accumulate(h, x, 1.0)
    return status

def gsl_histogram_accumulate(h, x, weight):
    n = h.n
    index = [0]
    status = find(h.n, h.range_, x, (index, 0))
    if status:
        return 1
    if index[0] >= n:
        gsl_error('index lies outside valid range of 0 .. n - 1', 7)
        return 7
    h.bin[0][h.bin[1] + index[0]] += weight
    return 0
from .._err import gsl_error
