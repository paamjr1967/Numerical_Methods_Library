"""Translated from statistics/p_variance.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _nan

def gsl_stats_pvariance(data1, stride1, n1, data2, stride2, n2):
    if (n1 == 0 or n2 == 0) or n1 + n2 <= 2:
        return _nan
    else:
        ss1 = (n1 - 1 & 18446744073709551615) * gsl_stats_variance(data1, stride1, n1) if n1 > 1 else 0.0
        ss2 = (n2 - 1 & 18446744073709551615) * gsl_stats_variance(data2, stride2, n2) if n2 > 1 else 0.0
        pooled_variance = _fdiv(ss1 + ss2, n1 + n2 - 2 & 18446744073709551615)
        return pooled_variance

def gsl_stats_int_pvariance(data1, stride1, n1, data2, stride2, n2):
    if (n1 == 0 or n2 == 0) or n1 + n2 <= 2:
        return _nan
    else:
        ss1 = (n1 - 1 & 18446744073709551615) * gsl_stats_int_variance(data1, stride1, n1) if n1 > 1 else 0.0
        ss2 = (n2 - 1 & 18446744073709551615) * gsl_stats_int_variance(data2, stride2, n2) if n2 > 1 else 0.0
        pooled_variance = _fdiv(ss1 + ss2, n1 + n2 - 2 & 18446744073709551615)
        return pooled_variance
from ..statistics.variance import gsl_stats_int_variance, gsl_stats_variance
