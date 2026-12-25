"""jso

Copyright Nick Thompson, 2024

Translated from boost/math/optimization/jso.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class jso_parameters():
    _shared = ('initial_guess',)
    def __init__(self):
        self.lower_bounds = []
        self.upper_bounds = []
        self.initial_population_size = 0
        self.max_function_evaluations = 0
        self.threads = _thread__hardware_concurrency()
        self.initial_guess = None
def validate_jso_parameters(jso_params):
    oss = _basic_ostringstream()
    if jso_params.threads == 0:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/jso.hpp'), ':'), 64), ':'), 'validate_jso_parameters')
        _out(oss, ': Requested zero threads to perform the calculation, but at least 1 is required.')
        raise _invalid_argument(oss.str_())
    validate_bounds(jso_params.lower_bounds, jso_params.upper_bounds)
    dimension = len(jso_params.lower_bounds)
    if jso_params.initial_population_size == 0:
        jso_params.initial_population_size = _u64(_ceil(25.0 * _log(float(dimension) + 1.0) * _sqrt(float(dimension))))
        if jso_params.initial_population_size < jso_params.threads:
            jso_params.initial_population_size = jso_params.threads
    if jso_params.max_function_evaluations == 0:
        jso_params.max_function_evaluations = 10000 * dimension
    if jso_params.initial_population_size < 4:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/jso.hpp'), ':'), 85), ':'), 'validate_jso_parameters')
        _out(_out(_out(oss, ': The population size must be at least 4, but requested population size of '), jso_params.initial_population_size), '.')
        raise _invalid_argument(oss.str_())
    if jso_params.threads > jso_params.initial_population_size:
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/jso.hpp'), ':'), 92), ':'), 'validate_jso_parameters')
        _out(oss, ': There must be more individuals in the population than threads.')
        raise _invalid_argument(oss.str_())
    if jso_params.initial_guess is not None:
        validate_initial_guess(jso_params.initial_guess[0][jso_params.initial_guess[1]], jso_params.lower_bounds, jso_params.upper_bounds)
def jso(cost_function, jso_params, gen, target_value, cancellation, current_minimum_cost, queries):
    validate_jso_parameters(jso_params)
    archive = []
    population = random_initial_population(jso_params.lower_bounds, jso_params.upper_bounds, jso_params.initial_population_size, gen)
    if jso_params.initial_guess is not None:
        population[0] = _cp(jso_params.initial_guess[0][jso_params.initial_guess[1]])
    dimension = len(jso_params.lower_bounds)
    if current_minimum_cost is not None:
        current_minimum_cost[0][current_minimum_cost[1]].store(_inf)
    target_attained = _Atomic(False)
    cost = [_nan]*jso_params.initial_population_size
    for i in range(len(cost)):
        cost[i] = cost_function(population[i])
        if not _isnan(target_value) and cost[i] <= target_value:
            target_attained.store(True)
        if current_minimum_cost is not None and cost[i] < current_minimum_cost[0][current_minimum_cost[1]].v:
            current_minimum_cost[0][current_minimum_cost[1]].store(cost[i])
        if queries is not None:
            queries[0][queries[1]].append([_cp(population[i]), cost[i]])
    indices = best_indices(cost)
    function_evaluations = _Atomic(len(population))
    H = 5
    M_F = [0.3]*H
    M_CR = [0.8]*H
    unif01 = _uniform_real_distribution(0.0, 1.0)
    keep_going = not target_attained.v
    if cancellation is not None and cancellation[0][cancellation[1]].v:
        keep_going = False
    k = 0
    minimum_population_size = max(4, jso_params.threads)
    while keep_going:
        S_CR = []
        S_F = []
        delta_f = []
        for i2 in range(len(population)):
            ri = gen() % H
            mu_F = 0.9
            mu_CR = 0.9
            if ri != (H - 1) & 0xffffffffffffffff:
                mu_F = M_F[ri]
                mu_CR = M_CR[ri]
            crossover_probability = 0.0
            if mu_CR >= 0.0:
                normal = _normal_distribution(mu_CR, 0.1)
                crossover_probability = normal(gen)
                crossover_probability = _clamp(crossover_probability, 0.0, 1.0)
            if 4 * function_evaluations.v < jso_params.max_function_evaluations:
                crossover_probability = max(crossover_probability, 0.7)
            elif 2 * function_evaluations.v < jso_params.max_function_evaluations:
                crossover_probability = max(crossover_probability, 0.6)
            cauchy = _cauchy_distribution(mu_F, 0.1)
            F = 0.0
            while True:
                F = cauchy(gen)
                if F > 1.0:
                    F = 1.0
                if not F <= 0.0: break
            threshold = 0.7
            if 10 * function_evaluations.v < 6 * jso_params.max_function_evaluations and F > threshold:
                F = threshold
            p = 0.25 * (1.0 - _div(float(function_evaluations.v), float(2 * jso_params.max_function_evaluations)))
            Fw = 1.2 * F
            if 10 * function_evaluations.v < 4 * jso_params.max_function_evaluations:
                if 10 * function_evaluations.v < 2 * jso_params.max_function_evaluations:
                    Fw = 0.7 * F
                else:
                    Fw = 0.8 * F
            max_p_index = _u64(_ceil(p * float(len(indices))))
            p_best_idx = gen() % max_p_index
            r1 = 0
            while True:
                r1 = gen() % len(population)
                if not r1 == i2: break
            r2 = 0
            while True:
                r2 = gen() % (len(population) + len(archive))
                if not (r2 == r1 or r2 == i2): break
            trial_vector = []
            _resize(trial_vector, dimension, lambda: 0.0)
            xi = population[i2]
            xr1 = population[r1]
            xr2 = []
            if r2 < len(population):
                xr2 = _cp(population[r2])
            else:
                xr2 = _cp(archive[r2 - len(population)])
            x_p_best = population[p_best_idx]
            for j in range(dimension):
                guaranteed_changed_idx = gen() % dimension
                if unif01(gen) < crossover_probability or j == guaranteed_changed_idx:
                    tmp = xi[j] + Fw * (x_p_best[j] - xi[j]) + F * (xr1[j] - xr2[j])
                    lb = jso_params.lower_bounds[j]
                    ub = jso_params.upper_bounds[j]
                    trial_vector[j] = _clamp(tmp, lb, ub)
                else:
                    trial_vector[j] = population[i2][j]
            trial_cost = cost_function(trial_vector)
            function_evaluations.add(1)
            if _isnan(trial_cost):
                continue
            if queries is not None:
                queries[0][queries[1]].append([_cp(trial_vector), trial_cost])
            if trial_cost < cost[i2] or _isnan(cost[i2]):
                if not _isnan(target_value) and trial_cost <= target_value:
                    target_attained.store(True)
                if current_minimum_cost is not None and trial_cost < current_minimum_cost[0][current_minimum_cost[1]].v:
                    current_minimum_cost[0][current_minimum_cost[1]].store(trial_cost)
                if not _isnan(cost[i2]):
                    if crossover_probability > 1.0 or crossover_probability < 0.0:
                        raise _domain_error('Crossover probability is weird.')
                    if F > 1.0 or F < 0.0:
                        raise _domain_error('Scale factor (F) is weird.')
                    S_CR.append(crossover_probability)
                    S_F.append(F)
                    delta_f.append(abs(cost[i2] - trial_cost))
                if len(archive) < len(cost):
                    archive.append(_cp(population[i2]))
                else:
                    _resize(archive, len(cost), lambda: [])
                    idx = gen() % len(archive)
                    archive[idx] = _cp(population[i2])
                cost[i2] = trial_cost
                population[i2] = _cp(trial_vector)
        indices = best_indices(cost)
        if len(S_CR) > 0:
            weights = [_nan]*len(S_CR)
            delta_sum = 0.0
            for delta in delta_f:
                delta_sum += delta
            if delta_sum <= 0.0 or not _isfinite(delta_sum):
                oss = _basic_ostringstream()
                _out(_out(_out(_out(_out(oss, 'boost/math/optimization/jso.hpp'), ':'), 388), ':'), 'jso')
                _out(_out(_out(_out(_out(oss, "\n\tYou've hit a bug: The sum of improvements must be strictly positive, but got "), delta_sum), ' improvement from '), len(S_CR)), ' successful updates.\n')
                _out(_out(oss, '\tImprovements: {'), _hexfloat)
                for l in range((len(delta_f) - 1) & 0xffffffffffffffff):
                    _out(_out(oss, delta_f[l]), ', ')
                _out(_out(oss, delta_f[-1]), '}.\n')
                raise _logic_error(oss.str_())
            for i3 in range(len(weights)):
                weights[i3] = _div(delta_f[i3], delta_sum)
            M_CR[k] = weighted_lehmer_mean(S_CR, weights)
            M_F[k] = weighted_lehmer_mean(S_F, weights)
        k += 1
        if k == len(M_F):
            k = 0
        if target_attained.v:
            break
        if cancellation is not None and cancellation[0][cancellation[1]].v:
            break
        if function_evaluations.v >= jso_params.max_function_evaluations:
            break
        new_population_size = _u64(_round(_div(-float((jso_params.initial_population_size - minimum_population_size) & 0xffffffffffffffff) * float(function_evaluations.v), float(jso_params.max_function_evaluations)) + float(jso_params.initial_population_size)))
        num_erased = (len(population) - new_population_size) & 0xffffffffffffffff
        indices_to_erase = [0]*num_erased
        j2 = 0
        i4 = (len(population) - 1) & 0xffffffffffffffff
        while i4 >= new_population_size:
            indices_to_erase[(j2, j2 := j2 + 1)[0]] = indices[i4]
            i4 = (i4 - 1) & 0xffffffffffffffff
        _sort((indices_to_erase, len(indices_to_erase) - 1), (indices_to_erase, -1))
        for idx2 in indices_to_erase:
            _erase(population, _padd((population, 0), _s64(idx2)))
            _erase(cost, _padd((cost, 0), _s64(idx2)))
        _resize(indices, new_population_size, lambda: 0)
    return _cp(population[indices[0]])

# names of other modules; imported last because the modules refer to each other
from ..optimization.detail.common import best_indices, random_initial_population, validate_bounds, validate_initial_guess, weighted_lehmer_mean
