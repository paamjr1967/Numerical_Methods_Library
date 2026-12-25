"""bivariate_statistics

(C) Copyright Nick Thompson 2018.
(C) Copyright Matt Borland 2021.

Translated from boost/math/statistics/bivariate_statistics.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def means_and_covariance_seq_impl(u_begin, u_end, v_begin, v_end):
    cov = 0.0
    u_it = u_begin
    v_it = v_begin
    mu_u = (_t1 := (u_it, u_it := (u_it[0], u_it[1] + 1))[0])[0][_t1[1]]
    mu_v = (_t2 := (v_it, v_it := (v_it[0], v_it[1] + 1))[0])[0][_t2[1]]
    i = 1
    while u_it[1] != u_end[1] and v_it[1] != v_end[1]:
        u_temp = _div((_t3 := (u_it, u_it := (u_it[0], u_it[1] + 1))[0])[0][_t3[1]] - mu_u, float(i + 1))
        v_temp = (_t4 := (v_it, v_it := (v_it[0], v_it[1] + 1))[0])[0][_t4[1]] - mu_v
        cov += float(i) * u_temp * v_temp
        mu_u = mu_u + u_temp
        mu_v = mu_v + _div(v_temp, float(i + 1))
        i = i + 1
    if u_it[1] != u_end[1] or v_it[1] != v_end[1]:
        raise _domain_error('The size of each sample set must be the same to compute covariance')
    return [mu_u, mu_v, _div(cov, float(i)), float(i)]
def correlation_coefficient_seq_impl(u_begin, u_end, v_begin, v_end):
    cov = 0.0
    u_it = u_begin
    v_it = v_begin
    mu_u = (_t1 := (u_it, u_it := (u_it[0], u_it[1] + 1))[0])[0][_t1[1]]
    mu_v = (_t2 := (v_it, v_it := (v_it[0], v_it[1] + 1))[0])[0][_t2[1]]
    Qu = 0.0
    Qv = 0.0
    i = 1
    while u_it[1] != u_end[1] and v_it[1] != v_end[1]:
        u_tmp = (_t3 := (u_it, u_it := (u_it[0], u_it[1] + 1))[0])[0][_t3[1]] - mu_u
        v_tmp = (_t4 := (v_it, v_it := (v_it[0], v_it[1] + 1))[0])[0][_t4[1]] - mu_v
        Qu = Qu + _div(float(i) * u_tmp * u_tmp, float(i + 1))
        Qv = Qv + _div(float(i) * v_tmp * v_tmp, float(i + 1))
        cov += _div(float(i) * u_tmp * v_tmp, float(i + 1))
        mu_u = mu_u + _div(u_tmp, float(i + 1))
        mu_v = mu_v + _div(v_tmp, float(i + 1))
        i += 1
    if Qu == 0.0 or Qv == 0.0:
        return [mu_u, Qu, mu_v, Qv, cov, _nan, float(i)]
    rho = _div(cov, _sqrt(Qu * Qv))
    if rho > 1.0:
        rho = 1.0
    if rho < -1.0:
        rho = -1.0
    return [mu_u, Qu, mu_v, Qv, cov, rho, float(i)]
def means_and_covariance(u, v):
    temp = means_and_covariance_seq_impl((u, 0), (u, len(u)), (v, 0), (v, len(v)))
    return [temp[0], temp[1], temp[2]]
def means_and_covariance_2(u, v):
    return means_and_covariance(u, v)
def correlation_coefficient(u, v):
    return correlation_coefficient_seq_impl((u, 0), (u, len(u)), (v, 0), (v, len(v)))[5]
def correlation_coefficient_2(u, v):
    return correlation_coefficient(u, v)
