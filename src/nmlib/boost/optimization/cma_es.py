"""cma_es

Copyright Nick Thompson, 2024

Translated from boost/math/optimization/cma_es.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class cma_es_parameters():
    _shared = ('initial_guess',)
    def __init__(self):
        self.lower_bounds = []
        self.upper_bounds = []
        self.max_generations = 1000
        self.initial_guess = None
        self.population_size = 0
        self.learning_rate = 1.0
def validate_cma_es_parameters(params):
    oss = _basic_ostringstream()
    validate_bounds(params.lower_bounds, params.upper_bounds)
    if params.initial_guess is not None:
        validate_initial_guess(params.initial_guess[0][params.initial_guess[1]], params.lower_bounds, params.upper_bounds)
    n = len(params.upper_bounds)
    if params.population_size == 0:
        params.population_size = _u64(4.0 + _floor(3.0 * _log(n)))
    if params.learning_rate <= 0.0 or not _isfinite(params.learning_rate):
        _out(_out(_out(_out(_out(oss, 'boost/math/optimization/cma_es.hpp'), ':'), 83), ':'), 'validate_cma_es_parameters')
        _out(_out(_out(oss, ': The learning rate must be > 0, but got '), params.learning_rate), '.')
        raise _invalid_argument(oss.str_())
def cma_es(cost_function, params, gen, target_value, cancellation, current_minimum_cost, queries):
    validate_cma_es_parameters(params)
    n = len(params.lower_bounds)
    target_attained = _Atomic(False)
    lowest_cost = _Atomic(_inf)
    best_vector = []
    p_c = Matrix().init(n)
    p_sigma = Matrix().init(n)
    _resize(best_vector, n, lambda: _nan)
    for i in range(n):
        _wr(p_c.op_item(i), 0.0)
        _wr(p_sigma.op_item(i), 0.0)
    mu = params.population_size//2
    w_prime = [_nan]*params.population_size
    i2 = 0
    while i2 < params.population_size:
        w_prime[i2] = _log(_div(float(params.population_size + 1), float(2 * (i2 + 1))))
        i2 += 1
    positive_weight_sum = 0.0
    sq_weight_sum = 0.0
    for i3 in range(mu):
        positive_weight_sum += w_prime[i3]
        sq_weight_sum += w_prime[i3] * w_prime[i3]
    mu_eff = _div(positive_weight_sum * positive_weight_sum, sq_weight_sum)
    negative_weight_sum = 0.0
    sq_weight_sum = 0.0
    i4 = mu
    while i4 < params.population_size:
        negative_weight_sum += w_prime[i4]
        sq_weight_sum += w_prime[i4] * w_prime[i4]
        i4 += 1
    mu_eff_m = _div(negative_weight_sum * negative_weight_sum, sq_weight_sum)
    c_m = params.learning_rate
    c_sigma = _div(mu_eff + 2.0, float(n) + mu_eff + 5.0)
    d_sigma = 1.0 + 2.0 * max(0.0, _sqrt(_div(mu_eff - 1.0, float(n + 1))) - 1.0) + c_sigma
    c_c = _div(4.0 + _div(mu_eff, float(n)), float(n + 4) + _div(2.0 * mu_eff, float(n)))
    c_1 = _div(2.0, _pow(float(n) + 1.3, 2) + mu_eff)
    c_mu = min(1.0 - c_1, _div(2.0 * (0.25 + mu_eff + _div(1.0, mu_eff) - 2.0), float((n + 2) * (n + 2)) + mu_eff))
    alpha_mu_m = 1.0 + _div(c_1, c_mu)
    alpha_mu_eff_m = 1.0 + _div(2.0 * mu_eff_m, mu_eff + 2.0)
    alpha_m_pos_def = _div(1.0 - c_1 - c_mu, float(n) * c_mu)
    weights = [_nan]*params.population_size
    for i5 in range(mu):
        weights[i5] = _div(w_prime[i5], positive_weight_sum)
    min_alpha = min(alpha_mu_m, min(alpha_mu_eff_m, alpha_m_pos_def))
    i6 = mu
    while i6 < params.population_size:
        weights[i6] = _div(min_alpha * w_prime[i6], abs(negative_weight_sum))
        i6 += 1
    C = Matrix_Identity(n, n)
    mean_vector = []
    sigma = 0.3 * (params.upper_bounds[0] - params.lower_bounds[0])
    if params.initial_guess is not None:
        mean_vector = _cp(params.initial_guess[0][params.initial_guess[1]])
    else:
        mean_vector = _cp(random_initial_population(params.lower_bounds, params.upper_bounds, 1, gen)[0])
    initial_cost = cost_function(mean_vector)
    if not _isnan(initial_cost):
        best_vector = _cp(mean_vector)
        lowest_cost.store(initial_cost)
        if current_minimum_cost is not None:
            current_minimum_cost[0][current_minimum_cost[1]].store(initial_cost)
    generation = 0
    ys = [Matrix() for _ in range(params.population_size)]
    xs = [[] for _ in range(params.population_size)]
    costs = [_nan]*params.population_size
    weighted_avg_y = Matrix().init(n)
    z = Matrix().init(n)
    for x in xs:
        _resize(x, n, lambda: _nan)
    for y in ys:
        y.resize(n)
    dis = _normal_distribution(0.0, 1.0)
    while True:
        if cancellation is not None and cancellation[0][cancellation[1]].v:
            break
        eigensolver = SelfAdjointEigenSolver(C)
        if eigensolver.info() != 0:
            oss = _basic_ostringstream()
            _out(_out(_out(_out(_out(oss, 'boost/math/optimization/cma_es.hpp'), ':'), 253), ':'), 'cma_es')
            _out(oss, ': Could not decompose the covariance matrix as BDB^{T}.')
            raise _logic_error(oss.str_())
        B = _cp(eigensolver.eigenvectors())
        D = eigensolver.eigenvalues()
        _t3 = D.d
        for _t4 in range(len(_t3)):
            d = (_t3, _t4)
            if d[0][d[1]] <= 0.0 or _isnan(d[0][d[1]]):
                oss2 = _basic_ostringstream()
                _out(_out(_out(_out(_out(oss2, 'boost/math/optimization/cma_es.hpp'), ':'), 264), ':'), 'cma_es')
                _out(oss2, ': The covariance matrix is not positive definite. This breaks the evolution path computation downstream.\n')
                _out(op_lshift(_out(oss2, 'C=\n'), C), '\n')
                op_lshift(_out(oss2, 'Eigenvalues: '), D)
                raise _domain_error(oss2.str_())
            d[0][d[1]] = _sqrt(d[0][d[1]])
        k = 0
        while k < params.population_size:
            y2 = ys[k]
            x2 = xs[k]
            resample_counter = 0
            while True:
                for i7 in range(n):
                    _wr(z.op_item(i7), dis(gen))
                Dz = Matrix().init(n)
                for i8 in range(n):
                    _wr(Dz.op_item(i8), (_t6 := D.op_item(i8))[0][_t6[1]] * (_t7 := z.op_item(i8))[0][_t7[1]])
                _asg(y2, op_mul_4(B, Dz))
                for i9 in range(n):
                    x2[i9] = mean_vector[i9] + sigma * (_t9 := y2.op_item(i9))[0][_t9[1]]
                costs[k] = cost_function(x2)
                if (resample_counter, resample_counter := resample_counter + 1)[0] == 50:
                    oss3 = _basic_ostringstream()
                    _out(_out(_out(_out(_out(oss3, 'boost/math/optimization/cma_es.hpp'), ':'), 298), ':'), 'cma_es')
                    _out(oss3, ': 50 resamples was not sufficient to find an argument to the cost function which did not return NaN.')
                    _out(oss3, ' Giving up.')
                    raise _domain_error(oss3.str_())
                if not _isnan(costs[k]): break
            if queries is not None:
                queries[0][queries[1]].append([_cp(x2), costs[k]])
            if costs[k] < lowest_cost.v:
                lowest_cost.store(costs[k])
                best_vector = _cp(x2)
                if current_minimum_cost is not None and costs[k] < current_minimum_cost[0][current_minimum_cost[1]].v:
                    current_minimum_cost[0][current_minimum_cost[1]].store(costs[k])
                if lowest_cost.v < target_value:
                    target_attained.store(True)
                    break
            k += 1
        if target_attained.v:
            break
        if cancellation is not None and cancellation[0][cancellation[1]].v:
            break
        indices = best_indices(costs)
        for j in range(n):
            _wr(weighted_avg_y.op_item(j), 0.0)
            for i10 in range(mu):
                (_t12 := weighted_avg_y.op_item(j))[0][_t12[1]] += weights[i10] * (_t11 := ys[indices[i10]].op_item(j))[0][_t11[1]]
        for j2 in range(n):
            mean_vector[j2] = mean_vector[j2] + c_m * sigma * (_t13 := weighted_avg_y.op_item(j2))[0][_t13[1]]
        inv_D_B_transpose_y = op_mul_4(B.transpose(), weighted_avg_y)
        j3 = 0
        while j3 < inv_D_B_transpose_y.size():
            _wr(inv_D_B_transpose_y.op_item(j3 & 0xffffffffffffffff), _div((_t15 := inv_D_B_transpose_y.op_item(j3 & 0xffffffffffffffff))[0][_t15[1]], (_t14 := D.op_item(j3 & 0xffffffffffffffff))[0][_t14[1]]))
            j3 += 1
        C_inv_sqrt_y_avg = op_mul_4(B, inv_D_B_transpose_y)
        p_sigma_norm = 0.0
        for j4 in range(n):
            _wr(p_sigma.op_item(j4), (1.0 - c_sigma) * (_t17 := p_sigma.op_item(j4))[0][_t17[1]] + _sqrt(c_sigma * (2.0 - c_sigma) * mu_eff) * (_t18 := C_inv_sqrt_y_avg.op_item(j4))[0][_t18[1]])
            p_sigma_norm += (_t20 := p_sigma.op_item(j4))[0][_t20[1]] * (_t21 := p_sigma.op_item(j4))[0][_t21[1]]
        p_sigma_norm = _sqrt(p_sigma_norm)
        expectation_norm_0I = _sqrt(float(n)) * (1.0 - _div(1.0, float(4 * n)) + _div(1.0, float(21 * n * n)))
        sigma = sigma * _exp(_div(c_sigma * (_div(p_sigma_norm, expectation_norm_0I) - 1.0), d_sigma))
        h_sigma = 0.0
        rhs = (1.4 + _div(2.0, float(n + 1))) * expectation_norm_0I * _sqrt(1.0 - _pow(1.0 - c_sigma, 2 * (generation + 1)))
        if p_sigma_norm < rhs:
            h_sigma = 1.0
        p_c = op_add(op_mul(1.0 - c_c, p_c), op_mul(h_sigma * _sqrt(c_c * (2.0 - c_c) * mu_eff), weighted_avg_y))
        delta_h_sigma = (1.0 - h_sigma) * c_c * (2.0 - c_c)
        weight_sum = 0.0
        _t22 = weights
        for _t23 in range(len(_t22)):
            w = (_t22, _t23)
            weight_sum += w[0][w[1]]
        K = 1.0 + c_1 * delta_h_sigma - c_1 - c_mu * weight_sum
        C = op_add_2(op_mul_2(K, C), op_mul_3(op_mul(c_1, p_c), p_c.transpose()))
        i11 = 0
        while i11 < params.population_size//2:
            C.op_iadd(op_mul_3(op_mul(c_mu * weights[i11], ys[indices[i11]]), ys[indices[i11]].transpose()))
            i11 += 1
        i12 = params.population_size//2
        while i12 < params.population_size:
            D_inv_BTy = op_mul_4(B.transpose(), ys[indices[i12]])
            for j5 in range(n):
                _wr(D_inv_BTy.op_item(j5), _div((_t25 := D_inv_BTy.op_item(j5))[0][_t25[1]], (_t24 := D.op_item(j5))[0][_t24[1]]))
            squared_norm = D_inv_BTy.squaredNorm()
            K2 = _div(c_mu * weights[i12], squared_norm)
            C.op_iadd(op_mul_3(op_mul(K2, ys[indices[i12]]), ys[indices[i12]].transpose()))
            i12 += 1
        if not (generation, generation := generation + 1)[0] < params.max_generations: break
    return best_vector

# names of other modules; imported last because the modules refer to each other
from ..api import Matrix, Matrix_Identity, SelfAdjointEigenSolver, op_add, op_add_2, op_lshift, op_mul, op_mul_2, op_mul_3, op_mul_4
from ..optimization.detail.common import best_indices, random_initial_population, validate_bounds, validate_initial_guess
