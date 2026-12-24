"""Translated from statistics/trmean.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _floor, _int, _nan

def gsl_stats_trmean_from_sorted_data(trim, sorted_data, stride, size):
    sorted_data_b, sorted_data_o = sorted_data or _N
    if trim >= 0.5:
        return gsl_stats_median_from_sorted_data(sorted_data, stride, size)
    elif size == 0:
        return _nan
    else:
        ilow = _int(_floor(trim * size))
        ihigh = size - ilow - 1 & 18446744073709551615
        mean = 0.0
        k = 0.0
        for i in range(ilow, ihigh + 1):
            delta = sorted_data_b[sorted_data_o + i * stride] - mean
            k += 1.0
            mean += delta / k if k else _fdiv(delta, k)
        return mean

def gsl_stats_int_trmean_from_sorted_data(trim, sorted_data, stride, size):
    sorted_data_b, sorted_data_o = sorted_data or _N
    if trim >= 0.5:
        return gsl_stats_int_median_from_sorted_data(sorted_data, stride, size)
    elif size == 0:
        return _nan
    else:
        ilow = _int(_floor(trim * size))
        ihigh = size - ilow - 1 & 18446744073709551615
        mean = 0.0
        k = 0.0
        for i in range(ilow, ihigh + 1):
            delta = sorted_data_b[sorted_data_o + i * stride] - mean
            k += 1.0
            mean += delta / k if k else _fdiv(delta, k)
        return mean
from ..statistics.median import gsl_stats_int_median_from_sorted_data, gsl_stats_median_from_sorted_data
