"""single_pass

(C) Copyright Nick Thompson 2018
(C) Copyright Matt Borland 2020

Translated from boost/math/statistics/detail/single_pass.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def mean_sequential_impl(first, last):
    elements = (last[1] - first[1]) & 0xffffffffffffffff
    mu = _valarray([0.0, 0.0, 0.0, 0.0])
    temp = _valarray([0.0, 0.0, 0.0, 0.0])
    i = 1.0
    end = _padd(first, _s64((elements - elements % 4) & 0xffffffffffffffff))
    it = first
    while it[1] != end[1]:
        inv = _div(1.0, i)
        temp = [(_t1 := (it, it := (it[0], it[1] + 1))[0])[0][_t1[1]], (_t2 := (it, it := (it[0], it[1] + 1))[0])[0][_t2[1]], (_t3 := (it, it := (it[0], it[1] + 1))[0])[0][_t3[1]], (_t4 := (it, it := (it[0], it[1] + 1))[0])[0][_t4[1]]]
        temp = temp - mu
        temp = temp * inv
        mu = mu + temp
        i += 1.0
    num1 = float((elements - elements % 4) & 0xffffffffffffffff)/4.0
    num2 = num1 + float(elements % 4)
    while it[1] != last[1]:
        mu[3] += _div(it[0][it[1]] - mu[3], i)
        i += 1.0
        it = (it[0], it[1] + 1)
    return _div(num1 * _valarray(mu[slice(0, 0 + 3*1, 1)]).sum_() + num2 * mu[3], float(elements))
def variance_sequential_impl(first, last):
    M = first[0][first[1]]
    Q = 0.0
    k = 2.0
    M2 = 0.0
    n = 1
    it = _padd(first, 1)
    while it[1] != last[1]:
        tmp = _div(it[0][it[1]] - M, k)
        delta_1 = it[0][it[1]] - M
        Q += k * (k - 1.0) * tmp * tmp
        M += tmp
        k += 1.0
        delta_2 = it[0][it[1]] - M
        M2 += delta_1 * delta_2
        n += 1
        it = (it[0], it[1] + 1)
    return [M, M2, _div(Q, k - 1.0), float(n)]
def first_four_moments_sequential_impl(first, last):
    M1 = first[0][first[1]]
    M2 = 0.0
    M3 = 0.0
    M4 = 0.0
    n = 2.0
    it = _padd(first, 1)
    while it[1] != last[1]:
        delta21 = it[0][it[1]] - M1
        tmp = _div(delta21, n)
        M4 = M4 + tmp * (tmp * tmp * delta21 * ((n - 1.0) * (n * n - 3.0 * n + 3.0)) + 6.0 * tmp * M2 - 4.0 * M3)
        M3 = M3 + tmp * ((n - 1.0) * (n - 2.0) * delta21 * tmp - 3.0 * M2)
        M2 = M2 + tmp * (n - 1.0) * delta21
        M1 = M1 + tmp
        n += 1.0
        it = (it[0], it[1] + 1)
    return [M1, M2, M3, M4, n - 1.0]
def skewness_sequential_impl(first, last):
    M1 = first[0][first[1]]
    M2 = 0.0
    M3 = 0.0
    n = 2.0
    it = _padd(first, 1)
    while it[1] != last[1]:
        delta21 = it[0][it[1]] - M1
        tmp = _div(delta21, n)
        M3 += tmp * ((n - 1.0) * (n - 2.0) * delta21 * tmp - 3.0 * M2)
        M2 += tmp * (n - 1.0) * delta21
        M1 += tmp
        n += 1.0
        it = (it[0], it[1] + 1)
    var = _div(M2, n - 1.0)
    if var == 0.0:
        return 0.0
    skew = _div(M3, M2 * _sqrt(var))
    return skew
def gini_coefficient_sequential_impl(first, last):
    i = 1.0
    num = 0.0
    denom = 0.0
    it = first
    while it[1] != last[1]:
        num += it[0][it[1]] * i
        denom += it[0][it[1]]
        i += 1
        it = (it[0], it[1] + 1)
    if denom == 0.0:
        return 0.0
    return _div(_div(2.0 * num, denom) - i, i - 1.0)
def mode_impl(first, last, output):
    modes = []
    max_counter = 0
    while first[1] != last[1]:
        current_count = 0
        end_it = first
        while end_it[1] != last[1] and end_it[0][end_it[1]] == first[0][first[1]]:
            current_count += 1
            end_it = (end_it[0], end_it[1] + 1)
        if current_count > max_counter:
            _resize(modes, 1, lambda: 0.0)
            modes[0] = first[0][first[1]]
            max_counter = current_count
        elif current_count == max_counter:
            modes.append(first[0][first[1]])
        first = end_it
    return _move((modes, 0), (modes, len(modes)), output)
