"""Translated from statistics/minmax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _isnan, _nan

def gsl_stats_max(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return _nan
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi > max_:
            max_ = xi
        if _isnan(xi):
            return xi
    return max_

def gsl_stats_min(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return _nan
    min_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
        if _isnan(xi):
            return xi
    return min_

def gsl_stats_minmax(min_out, max_out, data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        min_out[0][min_out[1]] = _nan
        max_out[0][max_out[1]] = _nan
        return
    min_ = data_b[data_o + 0 * stride]
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
        if xi > max_:
            max_ = xi
        if _isnan(xi):
            min_ = xi
            max_ = xi
            break
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_stats_max_index(data, stride, n):
    data_b, data_o = data or _N
    max_index = 0
    if n == 0:
        return 0
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi > max_:
            max_ = xi
            max_index = i
        if _isnan(xi):
            return i
    return max_index

def gsl_stats_min_index(data, stride, n):
    data_b, data_o = data or _N
    min_index = 0
    if n == 0:
        return 0
    min_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
            min_index = i
        if _isnan(xi):
            return i
    return min_index

def gsl_stats_minmax_index(min_index_out, max_index_out, data, stride, n):
    data_b, data_o = data or _N
    min_index = 0
    max_index = 0
    if n == 0:
        min_index_out[0][min_index_out[1]] = 0
        max_index_out[0][max_index_out[1]] = 0
        return
    min_ = data_b[data_o + 0 * stride]
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
            min_index = i
        if xi > max_:
            max_ = xi
            max_index = i
        if _isnan(xi):
            min_index = i
            max_index = i
            break
    min_index_out[0][min_index_out[1]] = min_index
    max_index_out[0][max_index_out[1]] = max_index

def gsl_stats_int_max(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return 0
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi > max_:
            max_ = xi
    return max_

def gsl_stats_int_min(data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        return 0
    min_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
    return min_

def gsl_stats_int_minmax(min_out, max_out, data, stride, n):
    data_b, data_o = data or _N
    if n == 0:
        min_out[0][min_out[1]] = 0
        max_out[0][max_out[1]] = 0
        return
    min_ = data_b[data_o + 0 * stride]
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
        if xi > max_:
            max_ = xi
    min_out[0][min_out[1]] = min_
    max_out[0][max_out[1]] = max_

def gsl_stats_int_max_index(data, stride, n):
    data_b, data_o = data or _N
    max_index = 0
    if n == 0:
        return 0
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi > max_:
            max_ = xi
            max_index = i
    return max_index

def gsl_stats_int_min_index(data, stride, n):
    data_b, data_o = data or _N
    min_index = 0
    if n == 0:
        return 0
    min_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
            min_index = i
    return min_index

def gsl_stats_int_minmax_index(min_index_out, max_index_out, data, stride, n):
    data_b, data_o = data or _N
    min_index = 0
    max_index = 0
    if n == 0:
        min_index_out[0][min_index_out[1]] = 0
        max_index_out[0][max_index_out[1]] = 0
        return
    min_ = data_b[data_o + 0 * stride]
    max_ = data_b[data_o + 0 * stride]
    for i in range(n):
        xi = data_b[data_o + i * stride]
        if xi < min_:
            min_ = xi
            min_index = i
        if xi > max_:
            max_ = xi
            max_index = i
    min_index_out[0][min_index_out[1]] = min_index
    max_index_out[0][max_index_out[1]] = max_index
