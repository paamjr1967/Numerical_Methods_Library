"""t_test

(C) Copyright Nick Thompson 2019.
(C) Copyright Matt Borland 2021.

Translated from boost/math/statistics/t_test.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def one_sample_t_test_impl(sample_mean, sample_variance, num_samples, assumed_mean):
    test_statistic = _div(sample_mean - assumed_mean, _sqrt(_div(sample_variance, num_samples)))
    student = students_t_distribution_2(num_samples - 1.0)
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_students_t_2(student, -test_statistic)
    else:
        pvalue = 2.0 * cdf_students_t_2(student, test_statistic)
    return [test_statistic, pvalue]
def one_sample_t_test_impl_2(begin, end, assumed_mean):
    temp = mean_and_sample_variance_2(begin, end)
    mu = temp[0]
    s_sq = temp[1]
    return one_sample_t_test_impl(mu, s_sq, float(end[1] - begin[1]), assumed_mean)
def welchs_t_test_impl(mean_1, variance_1, size_1, mean_2, variance_2, size_2):
    dof_num = (_div(variance_1, size_1) + _div(variance_2, size_2)) * (_div(variance_1, size_1) + _div(variance_2, size_2))
    dof_denom = _div(_div(variance_1, size_1) * _div(variance_1, size_1), size_1 - 1.0) + _div(_div(variance_2, size_2) * _div(variance_2, size_2), size_2 - 1.0)
    dof = _div(dof_num, dof_denom)
    s_estimator = _sqrt(_div(variance_1, size_1) + _div(variance_2, size_2))
    test_statistic = _div(mean_1 - mean_2, s_estimator)
    student = students_t_distribution_2(dof)
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_students_t_2(student, -test_statistic)
    else:
        pvalue = 2.0 * cdf_students_t_2(student, test_statistic)
    return [test_statistic, pvalue]
def two_sample_t_test_impl(mean_1, variance_1, size_1, mean_2, variance_2, size_2):
    dof = size_1 + size_2 - 2.0
    pooled_std_dev = _sqrt(_div((size_1 - 1.0) * variance_1 + (size_2 - 1.0) * variance_2, dof))
    test_statistic = _div(mean_1 - mean_2, pooled_std_dev * _sqrt(_div(1.0, size_1) + _div(1.0, size_2)))
    student = students_t_distribution_2(dof)
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_students_t_2(student, -test_statistic)
    else:
        pvalue = 2.0 * cdf_students_t_2(student, test_statistic)
    return [test_statistic, pvalue]
def two_sample_t_test_impl_2(begin_1, end_1, begin_2, end_2):
    n1 = end_1[1] - begin_1[1]
    n2 = end_2[1] - begin_2[1]
    temp_1 = mean_and_sample_variance_2(begin_1, end_1)
    mean_1 = temp_1[0]
    variance_1 = temp_1[1]
    std_dev_1 = _sqrt(variance_1)
    temp_2 = mean_and_sample_variance_2(begin_2, end_2)
    mean_2 = temp_2[0]
    variance_2 = temp_2[1]
    std_dev_2 = _sqrt(variance_2)
    if std_dev_1 > 2.0 * std_dev_2 or std_dev_2 > 2.0 * std_dev_1:
        return welchs_t_test_impl(mean_1, variance_1, float(n1), mean_2, variance_2, float(n2))
    return two_sample_t_test_impl(mean_1, variance_1, float(n1), mean_2, variance_2, float(n2))
def paired_samples_t_test_impl(begin_1, end_1, begin_2, end_2):
    delta = []
    it_1 = begin_1
    it_2 = begin_2
    n = 0
    while it_1[1] != end_1[1] and it_2[1] != end_2[1]:
        delta.append((_t1 := (it_1, it_1 := (it_1[0], it_1[1] + 1))[0])[0][_t1[1]] - (_t2 := (it_2, it_2 := (it_2[0], it_2[1] + 1))[0])[0][_t2[1]])
        n += 1
    if it_1[1] != end_1[1] or it_2[1] != end_2[1]:
        raise _domain_error('Both sets must have the same number of values.')
    temp = mean_and_sample_variance_2((delta, 0), (delta, len(delta)))
    delta_mean = temp[0]
    delta_std_dev = _sqrt(temp[1])
    test_statistic = _div(delta_mean, _div(delta_std_dev, _sqrt(n)))
    student = students_t_distribution_2(float((n - 1) & 0xffffffffffffffff))
    pvalue = 0.0
    if test_statistic > 0.0:
        pvalue = 2.0 * cdf_students_t_2(student, -test_statistic)
    else:
        pvalue = 2.0 * cdf_students_t_2(student, test_statistic)
    return [test_statistic, pvalue]
def one_sample_t_test(v, assumed_mean):
    return one_sample_t_test_impl_2((v, 0), (v, len(v)), assumed_mean)
def two_sample_t_test(u, v):
    return two_sample_t_test_impl_2((u, 0), (u, len(u)), (v, 0), (v, len(v)))
def paired_samples_t_test(u, v):
    return paired_samples_t_test_impl((u, 0), (u, len(u)), (v, 0), (v, len(v)))

# names of other modules; imported last because the modules refer to each other
from ..distributions.students_t import cdf_students_t_2, students_t_distribution_2
from ..statistics.univariate_statistics import mean_and_sample_variance_2
