"""Translated from statistics/ttest.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_stats_ttest(data1, stride1, n1, data2, stride2, n2):
    mean1 = gsl_stats_mean(data1, stride1, n1)
    mean2 = gsl_stats_mean(data2, stride2, n2)
    pv = gsl_stats_pvariance(data1, stride1, n1, data2, stride2, n2)
    t = _fdiv(mean1 - mean2, _sqrt(pv * ((1.0 / n1 if n1 else _fdiv(1.0, n1)) + (1.0 / n2 if n2 else _fdiv(1.0, n2)))))
    return t

def gsl_stats_int_ttest(data1, stride1, n1, data2, stride2, n2):
    mean1 = gsl_stats_int_mean(data1, stride1, n1)
    mean2 = gsl_stats_int_mean(data2, stride2, n2)
    pv = gsl_stats_int_pvariance(data1, stride1, n1, data2, stride2, n2)
    t = _fdiv(mean1 - mean2, _sqrt(pv * ((1.0 / n1 if n1 else _fdiv(1.0, n1)) + (1.0 / n2 if n2 else _fdiv(1.0, n2)))))
    return t
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
from ..statistics.p_variance import gsl_stats_int_pvariance, gsl_stats_pvariance
