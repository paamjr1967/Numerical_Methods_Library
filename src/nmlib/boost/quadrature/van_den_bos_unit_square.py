"""van_den_bos_unit_square

Copyright 2026 Nicholas Thompson and Matt Borland

Translated from boost/math/quadrature/van_den_bos_unit_square.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class van_den_bos_unit_square_level_view():
    _shared = ('node_indices', 'weights')
    def __init__(self):
        self.node_indices = None
        self.weights = None
        self.size = 0
    def point(self, index):
        node = self.node_indices[0][self.node_indices[1] + index]
        return [van_den_bos_unit_square_coordinates[node[0]], van_den_bos_unit_square_coordinates[node[1]]]
def van_den_bos_unit_square_level(level):
    if level >= 7:
        raise _out_of_range('van_den_bos_unit_square: requested level exceeds the precomputed hierarchy.')
    return _agg(van_den_bos_unit_square_level_view(), ('node_indices', 'weights', 'size'), ((van_den_bos_unit_square_node_indices, 0), van_den_bos_unit_square_weights()[level], van_den_bos_unit_square_sizes[level],))
def van_den_bos_unit_square(f, tolerance, error_estimate, L1, evaluations):
    if not (tolerance > 0.0):
        raise _domain_error('van_den_bos_unit_square: tolerance must be positive.')
    orbit_sums = []
    orbit_absolute_sums = []
    previous = 0.0
    current = 0.0
    current_l1 = 0.0
    current_error = _inf
    evaluation_count = 0
    have_previous = False
    previous_estimate_satisfied = False
    level_index = 0
    while level_index < 7:
        level = van_den_bos_unit_square_level(level_index)
        while len(orbit_sums) < level.size:
            point = level.point(len(orbit_sums))
            orbit_sum = 0.0
            orbit_absolute_sum = 0.0
            def f1(x, y):
                nonlocal evaluation_count, orbit_absolute_sum, orbit_sum
                value = f(x, y)
                orbit_sum += value
                orbit_absolute_sum += abs(value)
                evaluation_count += 1
            accumulate = f1
            x = point[0]
            y = point[1]
            if x == 0.5:
                accumulate(x, y)
                if y != 0.5:
                    accumulate(y, x)
                    accumulate(x, 1.0 - y)
                    accumulate(1.0 - y, x)
            elif x == y:
                accumulate(x, x)
                accumulate(1.0 - x, x)
                accumulate(x, 1.0 - x)
                accumulate(1.0 - x, 1.0 - x)
            else:
                accumulate(x, y)
                accumulate(y, x)
                accumulate(1.0 - x, y)
                accumulate(y, 1.0 - x)
                accumulate(x, 1.0 - y)
                accumulate(1.0 - y, x)
                accumulate(1.0 - x, 1.0 - y)
                accumulate(1.0 - y, 1.0 - x)
            orbit_sums.append(orbit_sum)
            orbit_absolute_sums.append(orbit_absolute_sum)
        current = 0.0
        current_l1 = 0.0
        j = 0
        while j < level.size:
            current += level.weights[0][level.weights[1] + j] * orbit_sums[j]
            current_l1 += level.weights[0][level.weights[1] + j] * orbit_absolute_sums[j]
            j += 1
        if have_previous:
            delta = abs(current - previous)
            scale = max(1.0, abs(current))
            roundoff_floor = 1.7763568394002505e-15 * scale
            current_error = max(delta, roundoff_floor)
            estimate_satisfied = current_error <= tolerance * scale
            if estimate_satisfied and previous_estimate_satisfied:
                break
            previous_estimate_satisfied = estimate_satisfied
        else:
            have_previous = True
        previous = current
        level_index += 1
    if error_estimate is not None:
        error_estimate[0][error_estimate[1]] = current_error
    if L1 is not None:
        L1[0][L1[1]] = current_l1
    if evaluations is not None:
        evaluations[0][evaluations[1]] = evaluation_count
    return current

# names of other modules; imported last because the modules refer to each other
from ..quadrature.detail.van_den_bos_unit_square_tables import van_den_bos_unit_square_coordinates, van_den_bos_unit_square_node_indices, van_den_bos_unit_square_sizes, van_den_bos_unit_square_weights
