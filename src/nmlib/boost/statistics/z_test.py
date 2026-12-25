"""z_test

(C) Copyright Matt Borland 2021.

Translated from boost/math/statistics/z_test.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def one_sample_z_test_impl(sample_mean, sample_variance, sample_size, assumed_mean):
    test_statistic = _div(sample_mean - assumed_mean, _div(sample_variance, _sqrt(sample_size)))
    z = normal_distribution_2(sample_size - 1.0, 1.0)
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_normal_2(z, -test_statistic)
    else:
        pvalue = 2.0 * cdf_normal_2(z, test_statistic)
    return [test_statistic, pvalue]
def one_sample_z_test_impl_2(begin, end, assumed_mean):
    temp = mean_and_sample_variance_2(begin, end)
    mu = temp[0]
    s_sq = temp[1]
    return one_sample_z_test_impl(mu, s_sq, float(end[1] - begin[1]), assumed_mean)
def two_sample_z_test_impl(mean_1, variance_1, size_1, mean_2, variance_2, size_2):
    test_statistic = _div(mean_1 - mean_2, _sqrt(_div(variance_1, size_1) + _div(variance_2, size_2)))
    z = normal_distribution_2(size_1 + size_2 - 1.0, 1.0)
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_normal_2(z, -test_statistic)
    else:
        pvalue = 2.0 * cdf_normal_2(z, test_statistic)
    return [test_statistic, pvalue]
def two_sample_z_test_impl_2(begin_1, end_1, begin_2, end_2):
    n1 = end_1[1] - begin_1[1]
    n2 = end_2[1] - begin_2[1]
    temp_1 = mean_and_sample_variance_2(begin_1, end_1)
    mean_1 = temp_1[0]
    variance_1 = temp_1[1]
    temp_2 = mean_and_sample_variance_2(begin_2, end_2)
    mean_2 = temp_2[0]
    variance_2 = temp_2[1]
    return two_sample_z_test_impl(mean_1, variance_1, float(n1), mean_2, variance_2, float(n2))
def one_sample_z_test(v, assumed_mean):
    return one_sample_z_test_impl_2((v, 0), (v, len(v)), assumed_mean)
def two_sample_z_test(u, v):
    return two_sample_z_test_impl_2((u, 0), (u, len(u)), (v, 0), (v, len(v)))

# names of other modules; imported last because the modules refer to each other
from ..distributions.normal import cdf_normal_2, normal_distribution_2
from ..statistics.univariate_statistics import mean_and_sample_variance_2
