"""Translated from histogram/calloc_range2d.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""
from .._rt import _N
from .._types import gsl_histogram2d

def gsl_histogram2d_calloc_range(nx, ny, xrange, yrange):
    xrange_b, xrange_o = xrange or _N
    yrange_b, yrange_o = yrange or _N
    if nx == 0:
        gsl_error('histogram length nx must be positive integer', 1)
        return None
    if ny == 0:
        gsl_error('histogram length ny must be positive integer', 1)
        return None
    for i in range(nx):
        if xrange_b[xrange_o + i] >= xrange_b[xrange_o + (i + 1)]:
            gsl_error('histogram xrange not in increasing order', 1)
            return None
    for j in range(ny):
        if yrange_b[yrange_o + j] >= yrange_b[yrange_o + (j + 1)]:
            gsl_error('histogram yrange not in increasing order', 1)
            return None
    h = gsl_histogram2d()
    if h is None:
        gsl_error('failed to allocate space for histogram struct', 8)
        return None
    h.xrange = ([0.0] * (nx + 1), 0)
    if h.xrange is None:
        gsl_error('failed to allocate space for histogram xrange', 8)
        return None
    h.yrange = ([0.0] * (ny + 1), 0)
    if h.yrange is None:
        gsl_error('failed to allocate space for histogram yrange', 8)
        return None
    h.bin = ([0.0] * (nx * ny), 0)
    if h.bin is None:
        gsl_error('failed to allocate space for histogram bins', 8)
        return None
    for i in range(nx + 1):
        h.xrange[0][h.xrange[1] + i] = xrange_b[xrange_o + i]
    for j in range(ny + 1):
        h.yrange[0][h.yrange[1] + j] = yrange_b[yrange_o + j]
    for i in range(nx):
        for j in range(ny):
            h.bin[0][h.bin[1] + (i * ny + j)] = 0.0
    h.nx = nx
    h.ny = ny
    return h
from .._err import gsl_error
