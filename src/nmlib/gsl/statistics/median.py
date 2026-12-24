"""Translated from statistics/median.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _nan

def gsl_stats_median_from_sorted_data(sorted_data, stride, n):
    sorted_data_b, sorted_data_o = sorted_data or _N
    lhs = (n - 1 & 18446744073709551615) // 2
    rhs = n // 2
    if n == 0:
        return _nan
    if lhs == rhs:
        median = sorted_data_b[sorted_data_o + lhs * stride]
    else:
        median = (sorted_data_b[sorted_data_o + lhs * stride] + sorted_data_b[sorted_data_o + rhs * stride]) / 2.0
    return median

def gsl_stats_median(data, stride, n):
    lhs = (n - 1 & 18446744073709551615) // 2
    rhs = n // 2
    if n == 0:
        return _nan
    if lhs == rhs:
        median = gsl_stats_select(data, stride, n, lhs)
    else:
        a = gsl_stats_select(data, stride, n, lhs)
        b = gsl_stats_select(data, stride, n, rhs)
        median = 0.5 * (a + b)
    return median

def gsl_stats_int_median_from_sorted_data(sorted_data, stride, n):
    sorted_data_b, sorted_data_o = sorted_data or _N
    lhs = (n - 1 & 18446744073709551615) // 2
    rhs = n // 2
    if n == 0:
        return _nan
    if lhs == rhs:
        median = float(sorted_data_b[sorted_data_o + lhs * stride])
    else:
        median = (sorted_data_b[sorted_data_o + lhs * stride] + sorted_data_b[sorted_data_o + rhs * stride]) / 2.0
    return median

def gsl_stats_int_median(data, stride, n):
    lhs = (n - 1 & 18446744073709551615) // 2
    rhs = n // 2
    if n == 0:
        return _nan
    if lhs == rhs:
        median = float(gsl_stats_int_select(data, stride, n, lhs))
    else:
        a = gsl_stats_int_select(data, stride, n, lhs)
        b = gsl_stats_int_select(data, stride, n, rhs)
        median = 0.5 * (a + b)
    return median
from ..statistics.select import gsl_stats_int_select, gsl_stats_select
