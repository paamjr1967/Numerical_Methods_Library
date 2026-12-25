"""random_search

Copyright Nick Thompson, 2024

Translated from boost/math/optimization/random_search.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class random_search_parameters():
    _shared = ('initial_guess',)
    def __init__(self):
        self.lower_bounds = []
        self.upper_bounds = []
        self.max_function_calls = 10000 * _thread__hardware_concurrency()
        self.initial_guess = None
        self.threads = _thread__hardware_concurrency()
def validate_random_search_parameters(params):
    oss = _basic_ostringstream()
    validate_bounds(params.lower_bounds, params.upper_bounds)
    if params.initial_guess is not None:
        validate_initial_guess(params.initial_guess[0][params.initial_guess[1]], params.lower_bounds, params.upper_bounds)
    if params.threads == 0:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/random_search.hpp'), ':'), 46), ':'), 'validate_random_search_parameters')
        _out(oss, ': There must be at least one thread.')
        raise _invalid_argument(oss.str_())
def random_search(cost_function, params, gen, target_value, cancellation, current_minimum_cost, queries):
    validate_random_search_parameters(params)
    dimension = len(params.lower_bounds)
    target_attained = _Atomic(False)
    lowest_cost = _Atomic(_inf)
    best_vector = []
    _resize(best_vector, dimension, lambda: _nan)
    if params.initial_guess is not None:
        initial_cost = cost_function(params.initial_guess[0][params.initial_guess[1]])
        if not _isnan(initial_cost):
            lowest_cost.store(initial_cost)
            best_vector = _cp(params.initial_guess[0][params.initial_guess[1]])
            if current_minimum_cost is not None:
                current_minimum_cost[0][current_minimum_cost[1]].store(initial_cost)
    mt = _mutex()
    thread_pool = []
    function_calls = _Atomic(0)
    j = 0
    while j < params.threads:
        seed = gen()
        def f1():
            g = _mersenne_twister_engine(seed)
            trial_vector = []
            local_queries = []
            _resize(trial_vector, dimension, lambda: _nan)
            while function_calls.v < params.max_function_calls:
                if cancellation is not None and cancellation[0][cancellation[1]].v:
                    break
                if target_attained.v:
                    break
                unif01 = _uniform_real_distribution(0.0, 1.0)
                for i in range(dimension):
                    trial_vector[i] = params.lower_bounds[i] + (params.upper_bounds[i] - params.lower_bounds[i]) * unif01(g)
                trial_cost = cost_function(trial_vector)
                function_calls.add(1)
                if _isnan(trial_cost):
                    continue
                if trial_cost < lowest_cost.v:
                    lowest_cost.store(trial_cost)
                    if current_minimum_cost is not None:
                        current_minimum_cost[0][current_minimum_cost[1]].store(trial_cost)
                    lock = None
                    _asg(best_vector, _cp(trial_vector))
                if queries is not None:
                    local_queries.append([_cp(trial_vector), trial_cost])
                if not _isnan(target_value) and trial_cost <= target_value:
                    target_attained.store(True)
            if queries is not None:
                lock2 = None
                _insert(queries[0][queries[1]], (queries[0][queries[1]], 0), (local_queries, 0), (local_queries, len(local_queries)))
        thread_pool.append(_thread(f1))
        j += 1
    for thread_v in thread_pool:
        thread_v.join()
    return best_vector

# names of other modules; imported last because the modules refer to each other
from ..optimization.detail.common import validate_bounds, validate_initial_guess
