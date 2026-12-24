"""Translated from histogram/oper2d.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_histogram2d_equal_bins_p(h1, h2):
    if h1.nx != h2.nx or h1.ny != h2.ny:
        return 0
    for i in range(h1.nx + 1):
        if h1.xrange[0][h1.xrange[1] + i] != h2.xrange[0][h2.xrange[1] + i]:
            return 0
    for i in range(h1.ny + 1):
        if h1.yrange[0][h1.yrange[1] + i] != h2.yrange[0][h2.yrange[1] + i]:
            return 0
    return 1

def gsl_histogram2d_add(h1, h2):
    if not gsl_histogram2d_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.nx * h1.ny):
        h1.bin[0][h1.bin[1] + i] += h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram2d_sub(h1, h2):
    if not gsl_histogram2d_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.nx * h1.ny):
        h1.bin[0][h1.bin[1] + i] -= h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram2d_mul(h1, h2):
    if not gsl_histogram2d_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.nx * h1.ny):
        h1.bin[0][h1.bin[1] + i] *= h2.bin[0][h2.bin[1] + i]
    return 0

def gsl_histogram2d_div(h1, h2):
    if not gsl_histogram2d_equal_bins_p(h1, h2):
        gsl_error('histograms have different binning', 4)
        return 4
    for i in range(h1.nx * h1.ny):
        h1.bin[0][h1.bin[1] + i] = _fdiv(h1.bin[0][h1.bin[1] + i], h2.bin[0][h2.bin[1] + i])
    return 0

def gsl_histogram2d_scale(h, scale):
    for i in range(h.nx * h.ny):
        h.bin[0][h.bin[1] + i] *= scale
    return 0

def gsl_histogram2d_shift(h, shift):
    for i in range(h.nx * h.ny):
        h.bin[0][h.bin[1] + i] += shift
    return 0
from .._err import gsl_error
