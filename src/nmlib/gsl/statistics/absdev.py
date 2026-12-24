"""Translated from statistics/absdev.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def gsl_stats_absdev(data, stride, n):
    mean = gsl_stats_mean(data, stride, n)
    return gsl_stats_absdev_m(data, stride, n, mean)

def gsl_stats_absdev_m(data, stride, n, mean):
    data_b, data_o = data or _N
    sum = 0.0
    for i in range(n):
        delta = abs(data_b[data_o + i * stride] - mean)
        sum += delta
    absdev = sum / n if n else _fdiv(sum, n)
    return absdev

def gsl_stats_int_absdev(data, stride, n):
    mean = gsl_stats_int_mean(data, stride, n)
    return gsl_stats_int_absdev_m(data, stride, n, mean)

def gsl_stats_int_absdev_m(data, stride, n, mean):
    data_b, data_o = data or _N
    sum = 0.0
    for i in range(n):
        delta = abs(float(data_b[data_o + i * stride]) - mean)
        sum += delta
    absdev = sum / n if n else _fdiv(sum, n)
    return absdev
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
