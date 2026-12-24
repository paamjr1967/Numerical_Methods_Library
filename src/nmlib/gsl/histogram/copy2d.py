"""Translated from histogram/copy2d.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""

def gsl_histogram2d_memcpy(dest, src):
    nx = src.nx
    ny = src.ny
    if dest.nx != src.nx or dest.ny != src.ny:
        gsl_error('histograms have different sizes, cannot copy', 4)
        return 4
    for i in range(nx + 1):
        dest.xrange[0][dest.xrange[1] + i] = src.xrange[0][src.xrange[1] + i]
    for i in range(ny + 1):
        dest.yrange[0][dest.yrange[1] + i] = src.yrange[0][src.yrange[1] + i]
    for i in range(nx * ny):
        dest.bin[0][dest.bin[1] + i] = src.bin[0][src.bin[1] + i]
    return 0

def gsl_histogram2d_clone(src):
    nx = src.nx
    ny = src.ny
    h = gsl_histogram2d_calloc_range(nx, ny, src.xrange, src.yrange)
    if h is None:
        gsl_error('failed to allocate space for histogram struct', 8)
        return None
    for i in range(nx * ny):
        h.bin[0][h.bin[1] + i] = src.bin[0][src.bin[1] + i]
    return h
from .._err import gsl_error
from ..histogram.calloc_range2d import gsl_histogram2d_calloc_range
