"""rank

(C) Copyright Matt Borland 2022

Translated from boost/math/statistics/detail/rank.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class pair_equal():
    def __init__(self):
        pass
    def __call__(self, a, b):
        return a[0] == b[0]
def rank(first, last):
    elements = (last[1] - first[1]) & 0xffffffffffffffff
    rank_vector = [[0.0, 0] for _ in range(elements)]
    i = 0
    while first[1] != last[1]:
        rank_vector[i] = [first[0][first[1]], i]
        i += 1
        first = (first[0], first[1] + 1)
    _sort((rank_vector, 0), (rank_vector, len(rank_vector)))
    _erase(rank_vector, _unique((rank_vector, 0), (rank_vector, len(rank_vector)), pair_equal()), (rank_vector, len(rank_vector)))
    elements = len(rank_vector)
    rank = [0.0, 0]
    result = [0]*elements
    i = 0
    while i < elements:
        if rank_vector[i][0] != rank[0]:
            rank = [rank_vector[i][0], i]
        result[rank_vector[i][1]] = rank[1]
        i += 1
    return result
def rank_2(first, last):
    return rank(first, last)
