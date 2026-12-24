"""Translated from statistics/skew.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_skew(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    sd = gsl_stats_sd_m(data, stride, n, mean)
    return gsl_stats_skew_m_sd(data, stride, n, mean, sd)

def gsl_stats_skew_m_sd(data, stride, n, mean, sd):
    data_b, data_o = data or _N
    skew = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        x = (data_b[data_o + i * stride] - mean) / sd if sd else _fdiv(data_b[data_o + i * stride] - mean, sd)
        skew += _fdiv(x * x * x - skew, i + 1)
    return skew

def gsl_stats_int_skew(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    sd = gsl_stats_int_sd_m(data, stride, n, mean)
    return gsl_stats_int_skew_m_sd(data, stride, n, mean, sd)

def gsl_stats_int_skew_m_sd(data, stride, n, mean, sd):
    data_b, data_o = data or _N
    skew = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        x = (data_b[data_o + i * stride] - mean) / sd if sd else _fdiv(data_b[data_o + i * stride] - mean, sd)
        skew += _fdiv(x * x * x - skew, i + 1)
    return skew
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
from ..statistics.variance import gsl_stats_int_sd_m, gsl_stats_sd_m
