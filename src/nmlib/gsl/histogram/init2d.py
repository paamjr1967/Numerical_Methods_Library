"""Translated from histogram/init2d.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_histogram2d

def make_uniform(range_, n, xmin, xmax):
    range__b, range__o = range_ or _N
    w = xmax - xmin
    for i in range(n):
        if gsl_finite(w):
            range__b[range__o + i] = xmin + _fdiv(w * float(i), float(n))
        else:
            f1 = _fdiv(float(n - i & 18446744073709551615), float(n))
            f2 = _fdiv(float(i), float(n))
            range__b[range__o + i] = f1 * xmin + f2 * xmax
    range__b[range__o + n] = xmax

def gsl_histogram2d_alloc(nx, ny):
    if nx == 0:
        gsl_error('histogram2d length nx must be positive integer', 1)
        return None
    if ny == 0:
        gsl_error('histogram2d length ny must be positive integer', 1)
        return None
    h = gsl_histogram2d()
    if h is None:
        gsl_error('failed to allocate space for histogram2d struct', 8)
        return None
    h.xrange = ([0.0] * (nx + 1), 0)
    if h.xrange is None:
        gsl_error('failed to allocate space for histogram2d x ranges', 8)
        return None
    h.yrange = ([0.0] * (ny + 1), 0)
    if h.yrange is None:
        gsl_error('failed to allocate space for histogram2d y ranges', 8)
        return None
    h.bin = ([0.0] * (nx * ny), 0)
    if h.bin is None:
        gsl_error('failed to allocate space for histogram bins', 8)
        return None
    h.nx = nx
    h.ny = ny
    return h

def gsl_histogram2d_calloc_uniform(nx, ny, xmin, xmax, ymin, ymax):
    if xmin >= xmax:
        gsl_error('xmin must be less than xmax', 4)
        return None
    if ymin >= ymax:
        gsl_error('ymin must be less than ymax', 4)
        return None
    h = gsl_histogram2d_calloc(nx, ny)
    if h is None:
        return h
    make_uniform(h.xrange, nx, xmin, xmax)
    make_uniform(h.yrange, ny, ymin, ymax)
    return h

def gsl_histogram2d_calloc(nx, ny):
    if nx == 0:
        gsl_error('histogram2d length nx must be positive integer', 1)
        return None
    if ny == 0:
        gsl_error('histogram2d length ny must be positive integer', 1)
        return None
    h = gsl_histogram2d()
    if h is None:
        gsl_error('failed to allocate space for histogram2d struct', 8)
        return None
    h.xrange = ([0.0] * (nx + 1), 0)
    if h.xrange is None:
        gsl_error('failed to allocate space for histogram2d x ranges', 8)
        return None
    h.yrange = ([0.0] * (ny + 1), 0)
    if h.yrange is None:
        gsl_error('failed to allocate space for histogram2d y ranges', 8)
        return None
    h.bin = ([0.0] * (nx * ny), 0)
    if h.bin is None:
        gsl_error('failed to allocate space for histogram bins', 8)
        return None
    for i in range(nx + 1):
        h.xrange[0][h.xrange[1] + i] = float(i)
    for i in range(ny + 1):
        h.yrange[0][h.yrange[1] + i] = float(i)
    for i in range(nx * ny):
        h.bin[0][h.bin[1] + i] = 0.0
    h.nx = nx
    h.ny = ny
    return h

def gsl_histogram2d_free(h):
    if not h is not None:
        return

def gsl_histogram2d_set_ranges_uniform(h, xmin, xmax, ymin, ymax):
    nx = h.nx
    ny = h.ny
    if xmin >= xmax:
        gsl_error('xmin must be less than xmax', 4)
        return 0
    if ymin >= ymax:
        gsl_error('ymin must be less than ymax', 4)
        return 0
    make_uniform(h.xrange, nx, xmin, xmax)
    make_uniform(h.yrange, ny, ymin, ymax)
    for i in range(nx * ny):
        h.bin[0][h.bin[1] + i] = 0.0
    return 0

def gsl_histogram2d_set_ranges(h, xrange, xsize, yrange, ysize):
    xrange_b, xrange_o = xrange or _N
    yrange_b, yrange_o = yrange or _N
    nx = h.nx
    ny = h.ny
    if xsize != nx + 1:
        gsl_error('size of xrange must match size of histogram', 4)
        return 0
    if ysize != ny + 1:
        gsl_error('size of yrange must match size of histogram', 4)
        return 0
    for i in range(nx + 1):
        h.xrange[0][h.xrange[1] + i] = xrange_b[xrange_o + i]
    for i in range(ny + 1):
        h.yrange[0][h.yrange[1] + i] = yrange_b[yrange_o + i]
    for i in range(nx * ny):
        h.bin[0][h.bin[1] + i] = 0.0
    return 0
from .._err import gsl_error
from ..sys.infnan import gsl_finite
