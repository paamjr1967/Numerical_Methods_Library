"""Translated from histogram/oper.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_histogram_equal_bins_p(h1, h2):
    if h1.n != h2.n:
        return 0
    for i in range(h1.n + 1):
        if h1.range_[0][h1.range_[1] + i] != h2.range_[0][h2.range_[1] + i]:
            return 0
    return 1

def gsl_histogram_add(h1, h2):
    if not gsl_histogram_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.n):
        h1.bin[0][h1.bin[1] + i] += h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram_sub(h1, h2):
    if not gsl_histogram_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.n):
        h1.bin[0][h1.bin[1] + i] -= h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram_mul(h1, h2):
    if not gsl_histogram_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.n):
        h1.bin[0][h1.bin[1] + i] *= h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram_div(h1, h2):
    if not gsl_histogram_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.n):
        h1.bin[0][h1.bin[1] + i] = _fdiv(h1.bin[0][h1.bin[1] + i], h2.bin[0][h2.bin[1] + i])
    return 0

def gsl_histogram_scale(h, scale):
    for i in range(h.n):
        h.bin[0][h.bin[1] + i] *= scale
    return 0

def gsl_histogram_shift(h, shift):
    for i in range(h.n):
        h.bin[0][h.bin[1] + i] += shift
    return 0
from .._err import gsl_error
