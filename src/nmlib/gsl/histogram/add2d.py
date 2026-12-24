"""Translated from histogram/add2d.c of the GNU Scientific Library 2.9.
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

def find2d(nx, xrange, ny, yrange, x, y, i, j):
    status = find(nx, xrange, x, i)
    if status:
        return status
    status = find(ny, yrange, y, j)
    if status:
        return status
    return 0

def gsl_histogram2d_increment(h, x, y):
    status = gsl_histogram2d_accumulate(h, x, y, 1.0)
    return status

def gsl_histogram2d_accumulate(h, x, y, weight):
    nx = h.nx
    ny = h.ny
    i = [0]
    j = [0]
    status = find2d(h.nx, h.xrange, h.ny, h.yrange, x, y, (i, 0), (j, 0))
    if status:
        return 1
    if i[0] >= nx:
        gsl_error('index lies outside valid range of 0 .. nx - 1', 7)
        return 7
    if j[0] >= ny:
        gsl_error('index lies outside valid range of 0 .. ny - 1', 7)
        return 7
    h.bin[0][h.bin[1] + (i[0] * ny + j[0])] += weight
    return 0
from .._err import gsl_error
