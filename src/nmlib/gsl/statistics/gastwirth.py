"""Translated from statistics/gastwirth.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _nan

def gsl_stats_gastwirth_from_sorted_data(sorted_data, stride, n):
    if n == 0:
        return _nan
    else:
        a = gsl_stats_quantile_from_sorted_data(sorted_data, stride, n, 0.3333333333333333)
        b = gsl_stats_median_from_sorted_data(sorted_data, stride, n)
        c = gsl_stats_quantile_from_sorted_data(sorted_data, stride, n, 0.6666666666666666)
        gastwirth = 0.3 * a + 0.4 * b + 0.3 * c
        return gastwirth

def gsl_stats_int_gastwirth_from_sorted_data(sorted_data, stride, n):
    if n == 0:
        return _nan
    else:
        a = gsl_stats_int_quantile_from_sorted_data(sorted_data, stride, n, 0.3333333333333333)
        b = gsl_stats_int_median_from_sorted_data(sorted_data, stride, n)
        c = gsl_stats_int_quantile_from_sorted_data(sorted_data, stride, n, 0.6666666666666666)
        gastwirth = 0.3 * a + 0.4 * b + 0.3 * c
        return gastwirth
from ..statistics.median import gsl_stats_int_median_from_sorted_data, gsl_stats_median_from_sorted_data
from ..statistics.quantiles import gsl_stats_int_quantile_from_sorted_data, gsl_stats_quantile_from_sorted_data
