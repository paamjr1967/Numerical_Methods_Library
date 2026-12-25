"""chatterjee_correlation

(C) Copyright Matt Borland 2022.
(C) Copyright Oleksandr Kornijcuk 2026.

Translated from boost/math/statistics/chatterjee_correlation.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def chatterjee_transform(begin, end):
    sum_ = 0
    while (begin := (begin[0], begin[1] + 1))[1] != end[1]:
        if begin[0][begin[1]] > (_t1 := _padd(begin, -1))[0][_t1[1]]:
            sum_ = (sum_ + ((begin[0][begin[1]] - (_t2 := _padd(begin, -1))[0][_t2[1]]) & 0xffffffffffffffff)) & 0xffffffffffffffff
        else:
            sum_ = (sum_ + (((_t3 := _padd(begin, -1))[0][_t3[1]] - begin[0][begin[1]]) & 0xffffffffffffffff)) & 0xffffffffffffffff
    return sum_
def chatterjee_correlation_seq_impl(u_begin, u_end, v_begin, v_end):
    rank_vector = rank_2(v_begin, v_end)
    sum_ = chatterjee_transform((rank_vector, 0), (rank_vector, len(rank_vector)))
    result = 1.0 - _div(float(3 * sum_), float((len(rank_vector) * len(rank_vector) - 1) & 0xffffffffffffffff))
    if abs(result - 1.0) < 2.220446049250313e-16:
        return _nan
    return result
def chatterjee_correlation(u, v):
    return chatterjee_correlation_seq_impl((u, 0), (u, len(u)), (v, 0), (v, len(v)))

# names of other modules; imported last because the modules refer to each other
from ..statistics.detail.rank import rank_2
