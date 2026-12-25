"""univariate_statistics

(C) Copyright Nick Thompson 2018.
(C) Copyright Matt Borland 2020.

Translated from boost/math/statistics/univariate_statistics.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def mean_2(first, last):
    return mean_sequential_impl(first, last)
def mean_3(first, last):
    return mean_2(first, last)
def mean_4(v):
    return mean_2((v, 0), (v, len(v)))
def variance_2(first, last):
    return variance_sequential_impl(first, last)[2]
def variance_3(v):
    return variance_2((v, 0), (v, len(v)))
def sample_variance(first, last):
    n = last[1] - first[1]
    return _div(float(n) * variance_2(first, last), float(n - 1))
def sample_variance_2(v):
    return sample_variance((v, 0), (v, len(v)))
def mean_and_sample_variance(first, last):
    results = variance_sequential_impl(first, last)
    return [results[0], _div(results[2] * results[3], results[3] - 1.0)]
def mean_and_sample_variance_2(first, last):
    return mean_and_sample_variance(first, last)
def first_four_moments(first, last):
    results = first_four_moments_sequential_impl(first, last)
    return [results[0], _div(results[1], results[4]), _div(results[2], results[4]), _div(results[3], results[4])]
def first_four_moments_2(first, last):
    return first_four_moments(first, last)
def skewness_2(first, last):
    return skewness_sequential_impl(first, last)
def skewness_3(v):
    return skewness_2((v, 0), (v, len(v)))
def kurtosis(first, last):
    _tup = first_four_moments(first, last)
    M1 = _tup[0]
    M2 = _tup[1]
    M3 = _tup[2]
    M4 = _tup[3]
    if M2 == 0.0:
        return M2
    return _div(M4, M2 * M2)
def kurtosis_2(v):
    return kurtosis((v, 0), (v, len(v)))
def excess_kurtosis(first, last):
    return kurtosis(first, last) - 3.0
def excess_kurtosis_2(v):
    return excess_kurtosis((v, 0), (v, len(v)))
def median(first, last):
    num_elems = last[1] - first[1]
    if (num_elems & 1) != 0:
        middle = _padd(first, _idiv(num_elems - 1, 2))
        _nth_element(first, middle, last)
        return middle[0][middle[1]]
    middle2 = _padd(_padd(first, _idiv(num_elems, 2)), -1)
    _nth_element(first, middle2, last)
    _nth_element(middle2, _padd(middle2, 1), last)
    return (middle2[0][middle2[1]] + (_t1 := _padd(middle2, 1))[0][_t1[1]])/2.0
def median_2(v):
    return median((v, 0), (v, len(v)))
def gini_coefficient(first, last):
    if not _is_sorted(first, last):
        _sort(first, last)
    return gini_coefficient_sequential_impl(first, last)
def gini_coefficient_2(v):
    return gini_coefficient((v, 0), (v, len(v)))
def median_absolute_deviation(first, last, center):
    if _isnan(center):
        center = median(first, last)
    num_elems = last[1] - first[1]
    comparator = (lambda a, b: abs(a - center) < abs(b - center))
    if (num_elems & 1) != 0:
        middle = _padd(first, _idiv(num_elems - 1, 2))
        _nth_element(first, middle, last, comparator)
        return abs(middle[0][middle[1]] - center)
    middle2 = _padd(_padd(first, _idiv(num_elems, 2)), -1)
    _nth_element(first, middle2, last, comparator)
    _nth_element(middle2, _padd(middle2, 1), last, comparator)
    return (abs(middle2[0][middle2[1]] - center) + abs((_t1 := _padd(middle2, 1))[0][_t1[1]] - center))/2.0
def median_absolute_deviation_2(v, center):
    return median_absolute_deviation((v, 0), (v, len(v)), center)
def interquartile_range(first, last):
    m = last[1] - first[1]
    k = _idiv(m, 4)
    j = m - 4 * k
    if j == 2 or j == 3:
        q1 = _padd(first, k)
        q3 = _padd(_padd(_padd(first, 3 * k), j), -1)
        _nth_element(first, q1, last)
        Q1 = q1[0][q1[1]]
        _nth_element(q1, q3, last)
        Q3 = q3[0][q3[1]]
        return Q3 - Q1
    q1_2 = _padd(_padd(first, k), -1)
    q3_2 = _padd(_padd(_padd(first, 3 * k), -1), j)
    _nth_element(first, q1_2, last)
    a = q1_2[0][q1_2[1]]
    _nth_element(q1_2, _padd(q1_2, 1), last)
    b = (_t1 := _padd(q1_2, 1))[0][_t1[1]]
    Q1_2 = (a + b)/2.0
    _nth_element(q1_2, q3_2, last)
    a = q3_2[0][q3_2[1]]
    _nth_element(q3_2, _padd(q3_2, 1), last)
    b = (_t2 := _padd(q3_2, 1))[0][_t2[1]]
    Q3_2 = (a + b)/2.0
    return Q3_2 - Q1_2
def interquartile_range_2(v):
    return interquartile_range((v, 0), (v, len(v)))
def mode(first, last, output):
    if not _is_sorted(first, last):
        _sort(first, last)
    return mode_impl(first, last, output)
def mode_2(first, last, output):
    return mode(first, last, output)

# names of other modules; imported last because the modules refer to each other
from ..statistics.detail.single_pass import first_four_moments_sequential_impl, gini_coefficient_sequential_impl, mean_sequential_impl, mode_impl, skewness_sequential_impl, variance_sequential_impl
