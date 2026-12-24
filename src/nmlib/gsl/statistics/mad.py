"""Translated from statistics/mad.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_stats_mad0(data, stride, n, work):
    data_b, data_o = data or _N
    work_b, work_o = work or _N
    for i in range(n):
        work_b[work_o + i] = data_b[data_o + i * stride]
    median = gsl_stats_median(work, 1, n)
    for i in range(n):
        work_b[work_o + i] = abs(data_b[data_o + i * stride] - median)
    mad = gsl_stats_median(work, 1, n)
    return mad

def gsl_stats_mad(data, stride, n, work):
    mad0 = gsl_stats_mad0(data, stride, n, work)
    mad = 1.482602218505602 * mad0
    return mad

def gsl_stats_int_mad0(data, stride, n, work):
    data_b, data_o = data or _N
    work_b, work_o = work or _N
    for i in range(n):
        work_b[work_o + i] = float(data_b[data_o + i * stride])
    median = gsl_stats_median(work, 1, n)
    for i in range(n):
        work_b[work_o + i] = abs(float(data_b[data_o + i * stride]) - median)
    mad = gsl_stats_median(work, 1, n)
    return mad

def gsl_stats_int_mad(data, stride, n, work):
    mad0 = gsl_stats_int_mad0(data, stride, n, work)
    mad = 1.482602218505602 * mad0
    return mad
from ..statistics.median import gsl_stats_median
