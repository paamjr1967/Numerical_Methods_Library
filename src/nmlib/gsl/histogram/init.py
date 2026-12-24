"""Translated from histogram/init.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_histogram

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

def gsl_histogram_alloc(n):
    if n == 0:
        gsl_error('histogram length n must be positive integer', 1)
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
    h.n = n
    return h

def gsl_histogram_calloc_uniform(n, xmin, xmax):
    if xmin >= xmax:
        gsl_error('xmin must be less than xmax', 4)
        return None
    h = gsl_histogram_calloc(n)
    if h is None:
        return h
    make_uniform(h.range_, n, xmin, xmax)
    return h

def gsl_histogram_calloc(n):
    h = gsl_histogram_alloc(n)
    if h is None:
        return h
    for i in range(n + 1):
        h.range_[0][h.range_[1] + i] = float(i)
    for i in range(n):
        h.bin[0][h.bin[1] + i] = 0.0
    h.n = n
    return h

def gsl_histogram_free(h):
    if not h is not None:
        return

def gsl_histogram_set_ranges_uniform(h, xmin, xmax):
    n = h.n
    if xmin >= xmax:
        gsl_error('xmin must be less than xmax', 4)
        return 4
    make_uniform(h.range_, n, xmin, xmax)
    for i in range(n):
        h.bin[0][h.bin[1] + i] = 0.0
    return 0

def gsl_histogram_set_ranges(h, range_, size):
    range__b, range__o = range_ or _N
    n = h.n
    if size != n + 1:
        gsl_error('size of range must match size of histogram', 4)
        return 4
    for i in range(n + 1):
        h.range_[0][h.range_[1] + i] = range__b[range__o + i]
    for i in range(n):
        h.bin[0][h.bin[1] + i] = 0.0
    return 0
from .._err import gsl_error
from ..sys.infnan import gsl_finite
