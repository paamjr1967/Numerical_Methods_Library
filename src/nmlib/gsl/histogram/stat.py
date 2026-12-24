"""Translated from histogram/stat.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_histogram_mean(h):
    n = h.n
    wmean = 0.0
    W = 0.0
    for i in range(n):
        xi = (h.range_[0][h.range_[1] + (i + 1)] + h.range_[0][h.range_[1] + i]) / 2.0
        wi = h.bin[0][h.bin[1] + i]
        if wi > 0.0:
            W += wi
            wmean += (xi - wmean) * (wi / W if W else _fdiv(wi, W))
    return wmean

def gsl_histogram_variance(h):
    wmean = gsl_histogram_mean(h)
    n = h.n
    wvariance = 0.0
    W = 0.0
    for i in range(n):
        xi = (h.range_[0][h.range_[1] + (i + 1)] + h.range_[0][h.range_[1] + i]) / 2.0
        wi = h.bin[0][h.bin[1] + i]
        if wi > 0.0:
            delta = xi - wmean
            W += wi
            wvariance += (delta * delta - wvariance) * (wi / W if W else _fdiv(wi, W))
    return wvariance

def gsl_histogram_sigma(h):
    return _sqrt(gsl_histogram_variance(h))

def gsl_histogram_sum(h):
    sum = 0.0
    i = 0
    n = h.n
    while i < n:
        sum += h.bin[0][h.bin[1] + ((i := (i + 1)) - 1)]
    return sum
