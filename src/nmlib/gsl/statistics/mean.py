"""Translated from statistics/mean.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_mean(data, stride, size):
    data_b, data_o = data or _N
    mean = 0.0
    if size == 0:
        return _nan
    for i in range(size):
        mean += _fdiv(data_b[data_o + i * stride] - mean, i + 1)
    return mean

def gsl_stats_int_mean(data, stride, size):
    data_b, data_o = data or _N
    mean = 0.0
    if size == 0:
        return _nan
    for i in range(size):
        mean += _fdiv(data_b[data_o + i * stride] - mean, i + 1)
    return mean
