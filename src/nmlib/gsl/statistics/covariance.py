"""Translated from statistics/covariance.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan, _sqrt
from .._types import _gsl_vector_view

def compute_covariance(data1, stride1, data2, stride2, n, mean1, mean2):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    covariance = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        delta1 = data1_b[data1_o + i * stride1] - mean1
        delta2 = data2_b[data2_o + i * stride2] - mean2
        covariance += _fdiv(delta1 * delta2 - covariance, i + 1)
    return covariance

def gsl_stats_covariance_m(data1, stride1, data2, stride2, n, mean1, mean2):
    covariance = compute_covariance(data1, stride1, data2, stride2, n, mean1, mean2)
    return covariance * _fdiv(float(n), float(n - 1 & 18446744073709551615))

def gsl_stats_covariance(data1, stride1, data2, stride2, n):
    mean1 = gsl_stats_mean(data1, stride1, n)
    mean2 = gsl_stats_mean(data2, stride2, n)
    return gsl_stats_covariance_m(data1, stride1, data2, stride2, n, mean1, mean2)

def gsl_stats_correlation(data1, stride1, data2, stride2, n):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    sum_xsq = 0.0
    sum_ysq = 0.0
    sum_cross = 0.0
    if n == 0:
        return _nan
    mean_x = data1_b[data1_o + 0 * stride1]
    mean_y = data2_b[data2_o + 0 * stride2]
    for i in range(1, n):
        ratio = _fdiv(i, i + 1.0)
        delta_x = data1_b[data1_o + i * stride1] - mean_x
        delta_y = data2_b[data2_o + i * stride2] - mean_y
        sum_xsq += delta_x * delta_x * ratio
        sum_ysq += delta_y * delta_y * ratio
        sum_cross += delta_x * delta_y * ratio
        mean_x += _fdiv(delta_x, i + 1.0)
        mean_y += _fdiv(delta_y, i + 1.0)
    r = _fdiv(sum_cross, _sqrt(sum_xsq) * _sqrt(sum_ysq))
    return r

def gsl_stats_spearman(data1, stride1, data2, stride2, n, work):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    work_b, work_o = work or _N
    ranks1 = _gsl_vector_view()
    ranks2 = _gsl_vector_view()
    if n == 0:
        return _nan
    ranks1 = gsl_vector_view_array((work_b, work_o), n)
    ranks2 = gsl_vector_view_array((work_b, work_o + n), n)
    for i in range(n):
        gsl_vector_set(ranks1.vector, i, data1_b[data1_o + i * stride1])
        gsl_vector_set(ranks2.vector, i, data2_b[data2_o + i * stride2])
    gsl_sort_vector2(ranks1.vector, ranks2.vector)
    compute_rank(ranks1.vector)
    gsl_sort_vector2(ranks2.vector, ranks1.vector)
    compute_rank(ranks2.vector)
    r = gsl_stats_correlation(ranks1.vector.data, ranks1.vector.stride, ranks2.vector.data, ranks2.vector.stride, n)
    return r

def compute_int_covariance(data1, stride1, data2, stride2, n, mean1, mean2):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    covariance = 0.0
    if n == 0:
        return _nan
    for i in range(n):
        delta1 = data1_b[data1_o + i * stride1] - mean1
        delta2 = data2_b[data2_o + i * stride2] - mean2
        covariance += _fdiv(delta1 * delta2 - covariance, i + 1)
    return covariance

def gsl_stats_int_covariance_m(data1, stride1, data2, stride2, n, mean1, mean2):
    covariance = compute_int_covariance(data1, stride1, data2, stride2, n, mean1, mean2)
    return covariance * _fdiv(float(n), float(n - 1 & 18446744073709551615))

def gsl_stats_int_covariance(data1, stride1, data2, stride2, n):
    mean1 = gsl_stats_int_mean(data1, stride1, n)
    mean2 = gsl_stats_int_mean(data2, stride2, n)
    return gsl_stats_int_covariance_m(data1, stride1, data2, stride2, n, mean1, mean2)

def gsl_stats_int_correlation(data1, stride1, data2, stride2, n):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    sum_xsq = 0.0
    sum_ysq = 0.0
    sum_cross = 0.0
    if n == 0:
        return _nan
    mean_x = float(data1_b[data1_o + 0 * stride1])
    mean_y = float(data2_b[data2_o + 0 * stride2])
    for i in range(1, n):
        ratio = _fdiv(i, i + 1.0)
        delta_x = data1_b[data1_o + i * stride1] - mean_x
        delta_y = data2_b[data2_o + i * stride2] - mean_y
        sum_xsq += delta_x * delta_x * ratio
        sum_ysq += delta_y * delta_y * ratio
        sum_cross += delta_x * delta_y * ratio
        mean_x += _fdiv(delta_x, i + 1.0)
        mean_y += _fdiv(delta_y, i + 1.0)
    r = _fdiv(sum_cross, _sqrt(sum_xsq) * _sqrt(sum_ysq))
    return r

def gsl_stats_int_spearman(data1, stride1, data2, stride2, n, work):
    data1_b, data1_o = data1 or _N
    data2_b, data2_o = data2 or _N
    work_b, work_o = work or _N
    ranks1 = _gsl_vector_view()
    ranks2 = _gsl_vector_view()
    if n == 0:
        return _nan
    ranks1 = gsl_vector_view_array((work_b, work_o), n)
    ranks2 = gsl_vector_view_array((work_b, work_o + n), n)
    for i in range(n):
        gsl_vector_set(ranks1.vector, i, float(data1_b[data1_o + i * stride1]))
        gsl_vector_set(ranks2.vector, i, float(data2_b[data2_o + i * stride2]))
    gsl_sort_vector2(ranks1.vector, ranks2.vector)
    compute_rank(ranks1.vector)
    gsl_sort_vector2(ranks2.vector, ranks1.vector)
    compute_rank(ranks2.vector)
    r = gsl_stats_correlation(ranks1.vector.data, ranks1.vector.stride, ranks2.vector.data, ranks2.vector.stride, n)
    return r

def compute_rank(v):
    n = v.size
    i = 0
    while i < n - 1 & 18446744073709551615:
        vi = v.data[0][v.data[1] + i * v.stride]
        if vi == v.data[0][v.data[1] + (i + 1) * v.stride]:
            j = i + 2
            rank = 0.0
            while j < n and vi == v.data[0][v.data[1] + j * v.stride]:
                j += 1
            for k in range(i, j):
                rank += k + 1.0
            rank = _fdiv(rank, float(j - i & 18446744073709551615))
            for k in range(i, j):
                gsl_vector_set(v, k, rank)
            i = j
        else:
            gsl_vector_set(v, i, i + 1.0)
            i += 1
    if i == n - 1 & 18446744073709551615:
        gsl_vector_set(v, n - 1 & 18446744073709551615, float(n))
    return 0
from ..sort.sortvec import gsl_sort_vector2
from ..statistics.mean import gsl_stats_int_mean, gsl_stats_mean
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.view import gsl_vector_view_array
