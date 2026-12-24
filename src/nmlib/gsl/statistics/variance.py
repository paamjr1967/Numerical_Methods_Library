"""Translated from statistics/variance.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan, _sqrt

def compute_variance(data, stride, n, mean):
    data_b, data_o = data or _N
    variance = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        delta = data_b[data_o + i * stride] - mean
        variance += _fdiv(delta * delta - variance, i + 1)
    return variance

def compute_tss(data, stride, n, mean):
    data_b, data_o = data or _N
    tss = 0.0
    for i in range(n):
        delta = data_b[data_o + i * stride] - mean
        tss += delta * delta
    return tss

def gsl_stats_variance_with_fixed_mean(data, stride, n, mean):
    variance = compute_variance(data, stride, n, mean)
    return variance

def gsl_stats_sd_with_fixed_mean(data, stride, n, mean):
    variance = compute_variance(data, stride, n, mean)
    sd = _sqrt(variance)
    return sd

def gsl_stats_variance_m(data, stride, n, mean):
    variance = compute_variance(data, stride, n, mean)
    return variance * _fdiv(float(n), float(n - 1 & 18446744073709551615))

def gsl_stats_sd_m(data, stride, n, mean):
    variance = compute_variance(data, stride, n, mean)
    sd = _sqrt(variance * _fdiv(float(n), float(n - 1 & 18446744073709551615)))
    return sd

def gsl_stats_variance(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    return gsl_stats_variance_m(data, stride, n, mean)

def gsl_stats_sd(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    return gsl_stats_sd_m(data, stride, n, mean)

def gsl_stats_tss_m(data, stride, n, mean):
    tss = compute_tss(data, stride, n, mean)
    return tss

def gsl_stats_tss(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    return gsl_stats_tss_m(data, stride, n, mean)

def compute_int_variance(data, stride, n, mean):
    data_b, data_o = data or _N
    variance = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        delta = data_b[data_o + i * stride] - mean
        variance += _fdiv(delta * delta - variance, i + 1)
    return variance

def compute_int_tss(data, stride, n, mean):
    data_b, data_o = data or _N
    tss = 0.0
    for i in range(n):
        delta = data_b[data_o + i * stride] - mean
        tss += delta * delta
    return tss

def gsl_stats_int_variance_with_fixed_mean(data, stride, n, mean):
    variance = compute_int_variance(data, stride, n, mean)
    return variance

def gsl_stats_int_sd_with_fixed_mean(data, stride, n, mean):
    variance = compute_int_variance(data, stride, n, mean)
    sd = _sqrt(variance)
    return sd

def gsl_stats_int_variance_m(data, stride, n, mean):
    variance = compute_int_variance(data, stride, n, mean)
    return variance * _fdiv(float(n), float(n - 1 & 18446744073709551615))

def gsl_stats_int_sd_m(data, stride, n, mean):
    variance = compute_int_variance(data, stride, n, mean)
    sd = _sqrt(variance * _fdiv(float(n), float(n - 1 & 18446744073709551615)))
    return sd

def gsl_stats_int_variance(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    return gsl_stats_int_variance_m(data, stride, n, mean)

def gsl_stats_int_sd(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    return gsl_stats_int_sd_m(data, stride, n, mean)

def gsl_stats_int_tss_m(data, stride, n, mean):
    tss = compute_int_tss(data, stride, n, mean)
    return tss

def gsl_stats_int_tss(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    return gsl_stats_int_tss_m(data, stride, n, mean)
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
