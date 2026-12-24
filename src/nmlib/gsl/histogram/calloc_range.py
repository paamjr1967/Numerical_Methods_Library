"""Translated from histogram/calloc_range.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""
from .._rt import _N
from .._types import gsl_histogram

def gsl_histogram_calloc_range(n, range_):
    range__b, range__o = range_ or _N
    if n == 0:
        gsl_error('histogram length n must be positive integer', 1)
        return None
    for i in range(n):
        if range__b[range__o + i] >= range__b[range__o + (i + 1)]:
            gsl_error('histogram bin extremes  must be in increasing order', 1)
            return None
    h = gsl_histogram()
    if h is None:
        gsl_error('failed to allocate space for histogram struct', 8)
        return None
    h.range_ = ([0.0] * (n + 1), 0)
    if h.range_ is None:
        gsl_error('failed to allocate space for histogram ranges', 8)
        return None
    h.bin = ([0.0] * n, 0)
    if h.bin is None:
        gsl_error('failed to allocate space for histogram bins', 8)
        return None
    for i in range(n + 1):
        h.range_[0][h.range_[1] + i] = range__b[range__o + i]
    for i in range(n):
        h.bin[0][h.bin[1] + i] = 0.0
    h.n = n
    return h
from .._err import gsl_error
