"""Translated from histogram/get2d.c of the GNU Scientific Library 2.9.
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

def gsl_histogram2d_get(h, i, j):
    nx = h.nx
    ny = h.ny
    if i >= nx:
        gsl_error('index i lies outside valid range of 0 .. nx - 1', 1)
        return 0.0
    if j >= ny:
        gsl_error('index j lies outside valid range of 0 .. ny - 1', 1)
        return 0.0
    return h.bin[0][h.bin[1] + (i * ny + j)]

def gsl_histogram2d_get_xrange(h, i, xlower, xupper):
    nx = h.nx
    if i >= nx:
        gsl_error('index i lies outside valid range of 0 .. nx - 1', 1)
        return 1
    xlower[0][xlower[1]] = h.xrange[0][h.xrange[1] + i]
    xupper[0][xupper[1]] = h.xrange[0][h.xrange[1] + (i + 1)]
    return 0

def gsl_histogram2d_get_yrange(h, j, ylower, yupper):
    ny = h.ny
    if j >= ny:
        gsl_error('index j lies outside valid range of 0 .. ny - 1', 1)
        return 1
    ylower[0][ylower[1]] = h.yrange[0][h.yrange[1] + j]
    yupper[0][yupper[1]] = h.yrange[0][h.yrange[1] + (j + 1)]
    return 0

def gsl_histogram2d_find(h, x, y, i, j):
    status = find(h.nx, h.xrange, x, i)
    if status:
        gsl_error('x not found in range of h', 1)
        return 1
    status = find(h.ny, h.yrange, y, j)
    if status:
        gsl_error('y not found in range of h', 1)
        return 1
    return 0
from .._err import gsl_error
