"""common

Copyright Nick Thompson, 2024

Translated from boost/math/optimization/detail/common.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def validate_bounds(lower_bounds, upper_bounds):
    oss = _basic_ostringstream()
    if len(lower_bounds) == 0:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 35), ':'), 'validate_bounds')
        _out(oss, ': The dimension of the problem cannot be zero.')
        raise _domain_error(oss.str_())
    if len(upper_bounds) != len(lower_bounds):
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 40), ':'), 'validate_bounds')
        _out(oss, ': There must be the same number of lower bounds as upper bounds, but given ')
        _out(_out(_out(_out(oss, len(upper_bounds)), ' upper bounds, and '), len(lower_bounds)), ' lower bounds.')
        raise _domain_error(oss.str_())
    for i in range(len(lower_bounds)):
        lb = lower_bounds[i]
        ub = upper_bounds[i]
        if lb > ub:
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 49), ':'), 'validate_bounds')
            _out(_out(_out(_out(_out(oss, ': The upper bound must be greater than or equal to the lower bound, but the upper bound is '), ub), ' and the lower is '), lb), '.')
            raise _domain_error(oss.str_())
        if not _isfinite(lb):
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 55), ':'), 'validate_bounds')
            _out(_out(_out(oss, ': The lower bound must be finite, but got '), lb), '.')
            _out(oss, ' For infinite bounds, emulate with std::numeric_limits<Real>::lower() or use a standard infinite->finite transform.')
            raise _domain_error(oss.str_())
        if not _isfinite(ub):
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 62), ':'), 'validate_bounds')
            _out(_out(_out(oss, ': The upper bound must be finite, but got '), ub), '.')
            _out(oss, ' For infinite bounds, emulate with std::numeric_limits<Real>::max() or use a standard infinite->finite transform.')
            raise _domain_error(oss.str_())
def random_initial_population(lower_bounds, upper_bounds, initial_population_size, gen):
    has_resize = True
    population = [[] for _ in range(initial_population_size)]
    dimension = len(lower_bounds)
    for i in range(len(population)):
        _resize(population[i], dimension, lambda: 0.0)
    dis = _uniform_real_distribution(0.0, 1.0)
    for i2 in range(len(population)):
        for j in range(dimension):
            lb = lower_bounds[j]
            ub = upper_bounds[j]
            population[i2][j] = lb + dis(gen) * (ub - lb)
    return population
def validate_initial_guess(initial_guess, lower_bounds, upper_bounds):
    oss = _basic_ostringstream()
    dimension = len(lower_bounds)
    if len(initial_guess) != dimension:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 126), ':'), 'validate_initial_guess')
        _out(oss, ': The initial guess must have the same dimensions as the problem,')
        _out(_out(_out(_out(_out(oss, ', but the problem size is '), dimension), ' and the initial guess has '), len(initial_guess)), ' elements.')
        raise _domain_error(oss.str_())
    for i in range(dimension):
        lb = lower_bounds[i]
        ub = upper_bounds[i]
        if not _isfinite(initial_guess[i]):
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 136), ':'), 'validate_initial_guess')
            _out(_out(_out(_out(_out(oss, ': At index '), i), ', the initial guess is '), initial_guess[i]), ', make sure all elements of the initial guess are finite.')
            raise _domain_error(oss.str_())
        if initial_guess[i] < lb or initial_guess[i] > ub:
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 142), ':'), 'validate_initial_guess')
            _out(_out(_out(_out(_out(_out(_out(_out(_out(oss, ': At index '), i), ' the initial guess '), initial_guess[i]), ' is not in the bounds ['), lb), ', '), ub), '].')
            raise _domain_error(oss.str_())
def best_indices(function_values):
    n = len(function_values)
    indices = [0]*n
    for i in range(n):
        indices[i] = i
    def f1(a, b):
        if _isnan(function_values[a]):
            return False
        if _isnan(function_values[b]):
            return True
        return function_values[a] < function_values[b]
    _sort((indices, 0), (indices, len(indices)), f1)
    return indices
def weighted_lehmer_mean(values, weights):
    if len(values) != len(weights):
        oss = _basic_ostringstream()
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/detail/common.hpp'), ':'), 176), ':'), 'weighted_lehmer_mean')
        _out(_out(_out(_out(_out(oss, ': There must be the same number of weights as values, but got '), len(values)), ' values and '), len(weights)), ' weights.')
        raise _logic_error(oss.str_())
    if len(values) == 0:
        oss2 = _basic_ostringstream()
        _out(_out(_out(_out(_out(oss2, 'boost/math/optimization/detail/common.hpp'), ':'), 182), ':'), 'weighted_lehmer_mean')
        _out(oss2, ': There must at least one value provided.')
        raise _logic_error(oss2.str_())
    numerator = 0.0
    denominator = 0.0
    for i in range(len(values)):
        if weights[i] < 0.0 or not _isfinite(weights[i]):
            oss3 = _basic_ostringstream()
            _out(_out(_out(_out(_out(oss3, 'boost/math/optimization/detail/common.hpp'), ':'), 192), ':'), 'weighted_lehmer_mean')
            _out(_out(_out(_out(_out(_out(_out(oss3, ': All weights must be positive and finite, but got received weight '), weights[i]), ' at index '), i), ' of '), len(weights)), '.')
            raise _domain_error(oss3.str_())
        tmp = weights[i] * values[i]
        numerator += tmp * values[i]
        denominator += tmp
    return _div(numerator, denominator)
