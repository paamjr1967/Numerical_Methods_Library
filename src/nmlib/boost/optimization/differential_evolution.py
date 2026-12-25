"""differential_evolution

Copyright Nick Thompson, 2024

Translated from boost/math/optimization/differential_evolution.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class differential_evolution_parameters():
    _shared = ('initial_guess',)
    def __init__(self):
        self.lower_bounds = []
        self.upper_bounds = []
        self.mutation_factor = 0.65
        self.crossover_probability = 0.5
        self.NP = 500
        self.max_generations = 1000
        self.initial_guess = None
        self.threads = _thread__hardware_concurrency()
def validate_differential_evolution_parameters(de_params):
    oss = _basic_ostringstream()
    validate_bounds(de_params.lower_bounds, de_params.upper_bounds)
    if de_params.NP < 4:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/differential_evolution.hpp'), ':'), 58), ':'), 'validate_differential_evolution_parameters')
        _out(_out(_out(oss, ': The population size must be at least 4, but requested population size of '), de_params.NP), '.')
        raise _invalid_argument(oss.str_())
    F = de_params.mutation_factor
    if (_isnan(F) or F >= 1.0) or F <= 0.0:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/differential_evolution.hpp'), ':'), 70), ':'), 'validate_differential_evolution_parameters')
        _out(_out(_out(oss, ': F in (0, 1) is required, but got F='), F), '.')
        raise _domain_error(oss.str_())
    if de_params.max_generations < 1:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/differential_evolution.hpp'), ':'), 75), ':'), 'validate_differential_evolution_parameters')
        _out(oss, ': There must be at least one generation.')
        raise _invalid_argument(oss.str_())
    if de_params.initial_guess is not None:
        validate_initial_guess(de_params.initial_guess[0][de_params.initial_guess[1]], de_params.lower_bounds, de_params.upper_bounds)
    if de_params.threads == 0:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/differential_evolution.hpp'), ':'), 83), ':'), 'validate_differential_evolution_parameters')
        _out(oss, ': There must be at least one thread.')
        raise _invalid_argument(oss.str_())
def differential_evolution(cost_function, de_params, gen, target_value, cancellation, current_minimum_cost, queries):
    validate_differential_evolution_parameters(de_params)
    dimension = len(de_params.lower_bounds)
    NP = de_params.NP
    population = random_initial_population(de_params.lower_bounds, de_params.upper_bounds, NP, gen)
    if de_params.initial_guess is not None:
        population[0] = _cp(de_params.initial_guess[0][de_params.initial_guess[1]])
    cost = [_nan]*NP
    target_attained = _Atomic(False)
    mt = _mutex()
    thread_pool = []
    threads = de_params.threads
    j = 0
    while j < threads:
        def f1(j2=j):
            i = j2
            while i < len(cost):
                cost[i] = cost_function(population[i])
                if current_minimum_cost is not None and cost[i] < current_minimum_cost[0][current_minimum_cost[1]].v:
                    current_minimum_cost[0][current_minimum_cost[1]].store(cost[i])
                if queries is not None:
                    lock = None
                    queries[0][queries[1]].append([_cp(population[i]), cost[i]])
                if not _isnan(target_value) and cost[i] <= target_value:
                    target_attained.store(True)
                i = i + threads
        thread_pool.append(_thread(f1))
        j += 1
    for thread_v in thread_pool:
        thread_v.join()
    trial_vectors = [[] for _ in range(NP)]
    for i in range(NP):
        _resize(trial_vectors[i], dimension, lambda: 0.0)
    thread_generators = [_mersenne_twister_engine() for _ in range(threads)]
    for j2 in range(threads):
        thread_generators[j2].seed(gen())
    updated_indices = [0]*NP
    generation = 0
    while generation < de_params.max_generations:
        if cancellation is not None and cancellation[0][cancellation[1]].v:
            break
        if target_attained.v:
            break
        _resize(thread_pool, 0, lambda: _thread())
        j3 = 0
        while j3 < threads:
            def f2(j4=j3):
                tlg = thread_generators[j4]
                unif01 = _uniform_real_distribution(0.0, 1.0)
                i2 = j4
                while i2 < len(cost):
                    if target_attained.v:
                        return
                    if cancellation is not None and cancellation[0][cancellation[1]].v:
                        return
                    r1 = 0
                    r2 = 0
                    r3 = 0
                    while True:
                        r1 = tlg() % NP
                        if not r1 == i2: break
                    while True:
                        r2 = tlg() % NP
                        if not (r2 == i2 or r2 == r1): break
                    while True:
                        r3 = tlg() % NP
                        if not ((r3 == i2 or r3 == r2) or r3 == r1): break
                    for k in range(dimension):
                        guaranteed_changed_idx = tlg() % dimension
                        if unif01(tlg) < de_params.crossover_probability or k == guaranteed_changed_idx:
                            tmp = population[r1][k] + de_params.mutation_factor * (population[r2][k] - population[r3][k])
                            lb = de_params.lower_bounds[k]
                            ub = de_params.upper_bounds[k]
                            trial_vectors[i2][k] = _clamp(tmp, lb, ub)
                        else:
                            trial_vectors[i2][k] = population[i2][k]
                    trial_cost = cost_function(trial_vectors[i2])
                    if _isnan(trial_cost):
                        i2 = i2 + threads
                        continue
                    if queries is not None:
                        lock = None
                        queries[0][queries[1]].append([_cp(trial_vectors[i2]), trial_cost])
                    if trial_cost < cost[i2] or _isnan(cost[i2]):
                        cost[i2] = trial_cost
                        if not _isnan(target_value) and cost[i2] <= target_value:
                            target_attained.store(True)
                        if current_minimum_cost is not None and cost[i2] < current_minimum_cost[0][current_minimum_cost[1]].v:
                            current_minimum_cost[0][current_minimum_cost[1]].store(cost[i2])
                        updated_indices[i2] = 1
                    i2 = i2 + threads
            thread_pool.append(_thread(f2))
            j3 += 1
        for thread_v2 in thread_pool:
            thread_v2.join()
        for i2 in range(NP):
            if updated_indices[i2] != 0:
                population[i2] = _cp(trial_vectors[i2])
                updated_indices[i2] = 0
        generation += 1
    it = _min_element((cost, 0), (cost, len(cost)))
    return _cp(population[it[1] - (cost, 0)[1]])

# names of other modules; imported last because the modules refer to each other
from ..optimization.detail.common import random_initial_population, validate_bounds, validate_initial_guess
