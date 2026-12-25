"""norms

(C) Copyright Nick Thompson 2018.

Translated from boost/math/tools/norms.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def total_variation(first, last):
    it = first
    tmp = it[0][it[1]]
    tv = 0.0
    while (it := (it[0], it[1] + 1))[1] != last[1]:
        tv += abs(it[0][it[1]] - tmp)
        tmp = it[0][it[1]]
    return tv
def total_variation_2(v):
    return total_variation((v, 0), (v, len(v)))
def sup_norm(first, last):
    pair_v = _minmax_element(first, last)
    if abs((_t1 := pair_v[0])[0][_t1[1]]) > abs((_t2 := pair_v[1])[0][_t2[1]]):
        return abs((_t3 := pair_v[0])[0][_t3[1]])
    return abs((_t4 := pair_v[1])[0][_t4[1]])
def sup_norm_2(v):
    return sup_norm((v, 0), (v, len(v)))
def l1_norm(first, last):
    l1 = 0.0
    it = first
    while it[1] != last[1]:
        l1 += abs(it[0][it[1]])
        it = (it[0], it[1] + 1)
    return l1
def l1_norm_2(v):
    return l1_norm((v, 0), (v, len(v)))
def l2_norm(first, last):
    l2 = 0.0
    it = first
    while it[1] != last[1]:
        l2 += it[0][it[1]] * it[0][it[1]]
        it = (it[0], it[1] + 1)
    result = _sqrt(l2)
    if not _isfinite(result):
        a = sup_norm(first, last)
        l2 = 0.0
        it2 = first
        while it2[1] != last[1]:
            tmp = _div(it2[0][it2[1]], a)
            l2 += tmp * tmp
            it2 = (it2[0], it2[1] + 1)
        return a * _sqrt(l2)
    return result
def l2_norm_2(v):
    return l2_norm((v, 0), (v, len(v)))
def l0_pseudo_norm(first, last):
    count = 0
    it = first
    while it[1] != last[1]:
        if it[0][it[1]] != 0.0:
            count += 1
        it = (it[0], it[1] + 1)
    return count
def l0_pseudo_norm_2(v):
    return l0_pseudo_norm((v, 0), (v, len(v)))
def hamming_distance(first1, last1, first2):
    count = 0
    it1 = first1
    it2 = first2
    while it1[1] != last1[1]:
        if (_t1 := (it1, it1 := (it1[0], it1[1] + 1))[0])[0][_t1[1]] != (_t2 := (it2, it2 := (it2[0], it2[1] + 1))[0])[0][_t2[1]]:
            count += 1
    return count
def hamming_distance_2(v, w):
    return hamming_distance((v, 0), (v, len(v)), (w, 0))
def lp_norm(first, last, p):
    lp = 0.0
    it = first
    while it[1] != last[1]:
        lp += _pow(abs(it[0][it[1]]), p)
        it = (it[0], it[1] + 1)
    result = _pow(lp, _div(1.0, float(p)))
    if not _isfinite(result):
        a = sup_norm(first, last)
        lp = 0.0
        it2 = first
        while it2[1] != last[1]:
            lp += _pow(_div(abs(it2[0][it2[1]]), a), p)
            it2 = (it2[0], it2[1] + 1)
        result = a * _pow(lp, _div(1.0, float(p)))
    return result
def lp_norm_2(v, p):
    return lp_norm((v, 0), (v, len(v)), p)
def lp_distance(first1, last1, first2, p):
    it1 = first1
    it2 = first2
    dist = 0.0
    while it1[1] != last1[1]:
        tmp = (_t1 := (it1, it1 := (it1[0], it1[1] + 1))[0])[0][_t1[1]] - (_t2 := (it2, it2 := (it2[0], it2[1] + 1))[0])[0][_t2[1]]
        dist += _pow(abs(tmp), p)
    return _pow(dist, _div(1.0, float(p)))
def lp_distance_2(v, w, p):
    return lp_distance((v, 0), (v, len(v)), (w, 0), p)
def l1_distance(first1, last1, first2):
    it1 = first1
    it2 = first2
    sum_ = 0.0
    while it1[1] != last1[1]:
        sum_ += abs((_t1 := (it1, it1 := (it1[0], it1[1] + 1))[0])[0][_t1[1]] - (_t2 := (it2, it2 := (it2[0], it2[1] + 1))[0])[0][_t2[1]])
    return sum_
def l1_distance_2(v, w):
    return l1_distance((v, 0), (v, len(v)), (w, 0))
def l2_distance(first1, last1, first2):
    it1 = first1
    it2 = first2
    sum_ = 0.0
    while it1[1] != last1[1]:
        tmp = (_t1 := (it1, it1 := (it1[0], it1[1] + 1))[0])[0][_t1[1]] - (_t2 := (it2, it2 := (it2[0], it2[1] + 1))[0])[0][_t2[1]]
        sum_ += tmp * tmp
    return _sqrt(sum_)
def l2_distance_2(v, w):
    return l2_distance((v, 0), (v, len(v)), (w, 0))
def sup_distance(first1, last1, first2):
    it1 = first1
    it2 = first2
    sup = 0.0
    while it1[1] != last1[1]:
        tmp = (_t1 := (it1, it1 := (it1[0], it1[1] + 1))[0])[0][_t1[1]] - (_t2 := (it2, it2 := (it2[0], it2[1] + 1))[0])[0][_t2[1]]
        if sup < abs(tmp):
            sup = abs(tmp)
    return sup
def sup_distance_2(v, w):
    return sup_distance((v, 0), (v, len(v)), (w, 0))
