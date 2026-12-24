"""Translated from statistics/quantiles.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _int, _nan

def gsl_stats_quantile_from_sorted_data(sorted_data, stride, n, f):
    sorted_data_b, sorted_data_o = sorted_data or _N
    if f < 0.0 or f > 1.0:
        gsl_error('invalid quantile fraction', 1)
        return 0.0
    else:
        index = f * (n - 1 & 18446744073709551615)
        lhs = _int(index) & 18446744073709551615
        delta = index - lhs
        if n == 0:
            return _nan
        if lhs == n - 1 & 18446744073709551615:
            result = sorted_data_b[sorted_data_o + lhs * stride]
        else:
            result = (1.0 - delta) * sorted_data_b[sorted_data_o + lhs * stride] + delta * sorted_data_b[sorted_data_o + (lhs + 1) * stride]
        return result

def gsl_stats_int_quantile_from_sorted_data(sorted_data, stride, n, f):
    sorted_data_b, sorted_data_o = sorted_data or _N
    if f < 0.0 or f > 1.0:
        gsl_error('invalid quantile fraction', 1)
        return 0.0
    else:
        index = f * (n - 1 & 18446744073709551615)
        lhs = _int(index) & 18446744073709551615
        delta = index - lhs
        if n == 0:
            return _nan
        if lhs == n - 1 & 18446744073709551615:
            result = float(sorted_data_b[sorted_data_o + lhs * stride])
        else:
            result = (1.0 - delta) * sorted_data_b[sorted_data_o + lhs * stride] + delta * sorted_data_b[sorted_data_o + (lhs + 1) * stride]
        return result
from .._err import gsl_error
