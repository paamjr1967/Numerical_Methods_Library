"""Translated from histogram/copy.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""

def gsl_histogram_memcpy(dest, src):
    n = src.n
    if dest.n != src.n:
        gsl_error('histograms have different sizes, cannot copy', 4)
        return 4
    for i in range(n + 1):
        dest.range_[0][dest.range_[1] + i] = src.range_[0][src.range_[1] + i]
    for i in range(n):
        dest.bin[0][dest.bin[1] + i] = src.bin[0][src.bin[1] + i]
    return 0

def gsl_histogram_clone(src):
    n = src.n
    h = gsl_histogram_calloc_range(n, src.range_)
    if h is None:
        gsl_error('failed to allocate space for histogram struct', 8)
        return None
    for i in range(n):
        h.bin[0][h.bin[1] + i] = src.bin[0][src.bin[1] + i]
    return h
from .._err import gsl_error
from ..histogram.calloc_range import gsl_histogram_calloc_range
