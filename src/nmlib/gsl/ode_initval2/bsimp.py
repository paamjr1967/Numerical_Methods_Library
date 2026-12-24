"""Translated from ode-initval2/bsimp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fdiv, _fill, _inf, _pow, _ps
from .._types import gsl_odeiv2_step_type

class bsimp_state_t(_Struct):
    __slots__ = ('d', 'a_mat', 'p_vec', 'x', 'k_current', 'k_choice', 'h_next', 'eps', 'yp', 'y_save', 'yerr_save', 'y_extrap_save', 'y_extrap_sequence', 'extrap_work', 'dfdt', 'y_temp', 'delta_temp', 'weight', 'dfdy', 'rhs_temp', 'delta', 'order')

    def __init__(self, d=None, a_mat=None, p_vec=None, x=None, k_current=0, k_choice=0, h_next=0.0, eps=0.0, yp=None, y_save=None, yerr_save=None, y_extrap_save=None, y_extrap_sequence=None, extrap_work=None, dfdt=None, y_temp=None, delta_temp=None, weight=None, dfdy=None, rhs_temp=None, delta=None, order=0):
        self.d = d
        self.a_mat = a_mat
        self.p_vec = p_vec
        self.x = [0.0] * 7 if x is None else x
        self.k_current = k_current
        self.k_choice = k_choice
        self.h_next = h_next
        self.eps = eps
        self.yp = yp
        self.y_save = y_save
        self.yerr_save = yerr_save
        self.y_extrap_save = y_extrap_save
        self.y_extrap_sequence = y_extrap_sequence
        self.extrap_work = extrap_work
        self.dfdt = dfdt
        self.y_temp = y_temp
        self.delta_temp = delta_temp
        self.weight = weight
        self.dfdy = dfdy
        self.rhs_temp = rhs_temp
        self.delta = delta
        self.order = order

    def copy(self):
        return bsimp_state_t(self.d, self.a_mat, self.p_vec, list(self.x), self.k_current, self.k_choice, self.h_next, self.eps, self.yp, self.y_save, self.yerr_save, self.y_extrap_save, self.y_extrap_sequence, self.extrap_work, self.dfdt, self.y_temp, self.delta_temp, self.weight, self.dfdy, self.rhs_temp, self.delta, self.order)
bd_sequence = [2, 6, 10, 14, 22, 34, 50, 70]

def stepper_set_driver_null(vstate, d):
    return 0

def compute_weights(y, w, dim):
    y_b, y_o = y or _N
    w_b, w_o = w or _N
    for i in range(dim):
        u = abs(y_b[y_o + i])
        w_b[w_o + i] = u if u > 0.0 else 1.0

def bsimp_deuf_kchoice(eps, dimension):
    safety_f = 0.25
    small_eps = safety_f * eps
    a_work = [0.0] * 8
    alpha = [0.0] * 49
    a_work[0] = bd_sequence[0] + 1.0
    for k in range(7):
        a_work[k + 1] = a_work[k] + bd_sequence[k + 1]
    else:
        k = max(0, 7)
    for i in range(7):
        alpha[7 * i + i] = 1.0
        for k in range(i):
            tmp1 = a_work[k + 1] - a_work[i + 1]
            tmp2 = (a_work[i + 1] - a_work[0] + 1.0) * (2 * k + 1)
            alpha[7 * k + i] = _pow(small_eps, tmp1 / tmp2 if tmp2 else _fdiv(tmp1, tmp2))
        else:
            k = max(0, i)
    a_work[0] += dimension
    for k in range(7):
        a_work[k + 1] = a_work[k] + bd_sequence[k + 1]
    else:
        k = max(0, 7)
    for k in range(6):
        if a_work[k + 2] > a_work[k + 1] * alpha[7 * k + (k + 1)]:
            break
    else:
        k = max(0, 6)
    return k & 18446744073709551615

def poly_extrap(d, x, i_step, x_i, y_i, y_0, y_0_err, work, dim):
    x_b, x_o = x or _N
    y_i_b, y_i_o = y_i or _N
    y_0_b, y_0_o = y_0 or _N
    y_0_err_b, y_0_err_o = y_0_err or _N
    work_b, work_o = work or _N
    _cpy(y_0_err, y_i, dim)
    _cpy(y_0, y_i, dim)
    if i_step == 0:
        for j in range(dim):
            gsl_matrix_set(d, 0, j, y_i_b[y_i_o + j])
    else:
        _cpy(work, y_i, dim)
        for k in range(i_step):
            delta = _fdiv(1.0, x_b[x_o + (i_step - k - 1)] - x_i)
            f1 = delta * x_i
            f2 = delta * x_b[x_o + (i_step - k - 1)]
            for j in range(dim):
                q_kj = d.data[0][d.data[1] + k * d.tda + j]
                gsl_matrix_set(d, k, j, y_0_err_b[y_0_err_o + j])
                delta = work_b[work_o + j] - q_kj
                y_0_err_b[y_0_err_o + j] = f1 * delta
                work_b[work_o + j] = f2 * delta
                y_0_b[y_0_o + j] += y_0_err_b[y_0_err_o + j]
        for j in range(dim):
            gsl_matrix_set(d, i_step, j, y_0_err_b[y_0_err_o + j])

def bsimp_step_local(vstate, dim, t0, h_total, n_step, y, yp, dfdt, dfdy, y_out, sys):
    y_b, y_o = y or _N
    yp_b, yp_o = yp or _N
    dfdt_b, dfdt_o = dfdt or _N
    y_out_b, y_out_o = y_out or _N
    state = _ps(vstate, bsimp_state_t)
    a_mat = state.a_mat
    p_vec = state.p_vec
    delta = state.delta
    delta_b, delta_o = delta or _N
    y_temp = state.y_temp
    y_temp_b, y_temp_o = y_temp or _N
    delta_temp = state.delta_temp
    delta_temp_b, delta_temp_o = delta_temp or _N
    rhs_temp = state.rhs_temp
    rhs_temp_b, rhs_temp_o = rhs_temp or _N
    w = state.weight
    w_b, w_o = w or _N
    y_temp_vec = gsl_vector_view_array(y_temp, dim)
    delta_temp_vec = gsl_vector_view_array(delta_temp, dim)
    rhs_temp_vec = gsl_vector_view_array(rhs_temp, dim)
    h = h_total / n_step if n_step else _fdiv(h_total, n_step)
    t = t0 + h
    max_sum = 100.0 * dim
    signum = [0]
    for i in range(dim):
        for j in range(dim):
            gsl_matrix_set(a_mat, i, j, -h * dfdy.data[0][dfdy.data[1] + i * dfdy.tda + j])
        gsl_matrix_set(a_mat, i, i, a_mat.data[0][a_mat.data[1] + i * a_mat.tda + i] + 1.0)
    gsl_linalg_LU_decomp(a_mat, p_vec, (signum, 0))
    compute_weights(y, w, dim)
    for i in range(dim):
        y_temp_b[y_temp_o + i] = h * (yp_b[yp_o + i] + h * dfdt_b[dfdt_o + i])
    gsl_linalg_LU_solve(a_mat, p_vec, y_temp_vec.vector, delta_temp_vec.vector)
    sum = 0.0
    for i in range(dim):
        di = delta_temp_b[delta_temp_o + i]
        delta_b[delta_o + i] = di
        y_temp_b[y_temp_o + i] = y_b[y_o + i] + di
        sum += _fdiv(abs(di), w_b[w_o + i])
    if sum > max_sum:
        return 5
    status = sys.function(t, y_temp, y_out, sys.params)
    if status:
        return status
    for n_inter in range(1, n_step):
        for i in range(dim):
            rhs_temp_b[rhs_temp_o + i] = h * y_out_b[y_out_o + i] - delta_b[delta_o + i]
        gsl_linalg_LU_solve(a_mat, p_vec, rhs_temp_vec.vector, delta_temp_vec.vector)
        sum = 0.0
        for i in range(dim):
            delta_b[delta_o + i] += 2.0 * delta_temp_b[delta_temp_o + i]
            y_temp_b[y_temp_o + i] += delta_b[delta_o + i]
            sum += _fdiv(abs(delta_b[delta_o + i]), w_b[w_o + i])
        if sum > max_sum:
            return 5
        t += h
        status = sys.function(t, y_temp, y_out, sys.params)
        if status:
            return status
    for i in range(dim):
        rhs_temp_b[rhs_temp_o + i] = h * y_out_b[y_out_o + i] - delta_b[delta_o + i]
    gsl_linalg_LU_solve(a_mat, p_vec, rhs_temp_vec.vector, delta_temp_vec.vector)
    sum = 0.0
    for i in range(dim):
        y_out_b[y_out_o + i] = y_temp_b[y_temp_o + i] + delta_temp_b[delta_temp_o + i]
        sum += _fdiv(abs(delta_temp_b[delta_temp_o + i]), w_b[w_o + i])
    if sum > max_sum:
        return 5
    return 0

def bsimp_alloc(dim):
    state = bsimp_state_t()
    state.d = gsl_matrix_alloc(7, dim)
    state.a_mat = gsl_matrix_alloc(dim, dim)
    state.p_vec = gsl_permutation_alloc(dim)
    state.yp = ([0.0] * dim, 0)
    state.y_save = ([0.0] * dim, 0)
    state.yerr_save = ([0.0] * dim, 0)
    state.y_extrap_save = ([0.0] * dim, 0)
    state.y_extrap_sequence = ([0.0] * dim, 0)
    state.extrap_work = ([0.0] * dim, 0)
    state.dfdt = ([0.0] * dim, 0)
    state.y_temp = ([0.0] * dim, 0)
    state.delta_temp = ([0.0] * dim, 0)
    state.weight = ([0.0] * dim, 0)
    state.dfdy = gsl_matrix_alloc(dim, dim)
    state.rhs_temp = ([0.0] * dim, 0)
    state.delta = ([0.0] * dim, 0)
    k_choice = bsimp_deuf_kchoice(1.4901161193847656e-08, dim)
    state.k_choice = k_choice
    state.k_current = k_choice
    state.order = 2 * k_choice
    state.h_next = -1.3407807929942596e+154
    return state

def bsimp_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, bsimp_state_t)
    x = (state.x, 0)
    x_b, x_o = x or _N
    yp = state.yp
    y_save = state.y_save
    yerr_save = state.yerr_save
    y_extrap_sequence = state.y_extrap_sequence
    y_extrap_save = state.y_extrap_save
    extrap_work = state.extrap_work
    dfdt = state.dfdt
    d = state.d
    dfdy = state.dfdy
    t_local = t
    if h + t_local == t_local:
        return 15
    _cpy(y_extrap_save, y, dim)
    _cpy(y_save, y, dim)
    _cpy(yerr_save, yerr, dim)
    if dydt_in is not None:
        _cpy(yp, dydt_in, dim)
    else:
        s = sys.function(t_local, y, yp, sys.params)
        if s != 0:
            return s
    s = sys.jacobian(t_local, y, dfdy.data, dfdt, sys.params)
    if s != 0:
        return s
    k = 0
    while k <= state.k_current:
        N = bd_sequence[k] & 4294967295
        r = h / N if N else _fdiv(h, N)
        x_k = r * r
        status = bsimp_step_local(state, dim, t_local, h, N, y_extrap_save, yp, dfdt, dfdy, y_extrap_sequence, sys)
        if status == 5:
            for i in range(dim):
                yerr_b[yerr_o + i] = _inf
            break
        elif status != 0:
            return status
        x_b[x_o + k] = x_k
        poly_extrap(d, x, k, x_k, y_extrap_sequence, y, yerr, extrap_work, dim)
        k += 1
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y_save, dim)
            _cpy(yerr, yerr_save, dim)
            return s
    return 0

def bsimp_order(vstate):
    state = _ps(vstate, bsimp_state_t)
    return state.order

def bsimp_reset(vstate, dim):
    state = _ps(vstate, bsimp_state_t)
    state.h_next = 0.0
    _fill(state.yp, dim, 0.0)
    return 0

def bsimp_free(vstate):
    state = _ps(vstate, bsimp_state_t)
    gsl_matrix_free(state.dfdy)
    gsl_permutation_free(state.p_vec)
    gsl_matrix_free(state.a_mat)
    gsl_matrix_free(state.d)
bsimp_type = gsl_odeiv2_step_type('bsimp', 1, 1, bsimp_alloc, bsimp_apply, stepper_set_driver_null, bsimp_reset, bsimp_order, bsimp_free)
gsl_odeiv2_step_bsimp = bsimp_type
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.view import gsl_vector_view_array
