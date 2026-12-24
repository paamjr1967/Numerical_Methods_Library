"""Translated from statistics/lag1.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_lag1_autocorrelation(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    return gsl_stats_lag1_autocorrelation_m(data, stride, n, mean)

def gsl_stats_lag1_autocorrelation_m(data, stride, size, mean):
    data_b, data_o = data or _N
    q = 0.0
    if size == 0:
        return _nan
    v = (data_b[data_o + 0 * stride] - mean) * (data_b[data_o + 0 * stride] - mean)
    for i in range(1, size):
        delta0 = data_b[data_o + (i - 1) * stride] - mean
        delta1 = data_b[data_o + i * stride] - mean
        q += _fdiv(delta0 * delta1 - q, i + 1)
        v += _fdiv(delta1 * delta1 - v, i + 1)
    r1 = q / v if v else _fdiv(q, v)
    return r1

def gsl_stats_int_lag1_autocorrelation(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    return gsl_stats_int_lag1_autocorrelation_m(data, stride, n, mean)

def gsl_stats_int_lag1_autocorrelation_m(data, stride, size, mean):
    data_b, data_o = data or _N
    q = 0.0
    if size == 0:
        return _nan
    v = (data_b[data_o + 0 * stride] - mean) * (data_b[data_o + 0 * stride] - mean)
    for i in range(1, size):
        delta0 = data_b[data_o + (i - 1) * stride] - mean
        delta1 = data_b[data_o + i * stride] - mean
        q += _fdiv(delta0 * delta1 - q, i + 1)
        v += _fdiv(delta1 * delta1 - v, i + 1)
    r1 = q / v if v else _fdiv(q, v)
    return r1
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
