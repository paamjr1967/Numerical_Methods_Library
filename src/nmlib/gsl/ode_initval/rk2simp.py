"""Translated from ode-initval/rk2simp.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Tuomo Keskitalo
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv_step_type

class rk2simp_state_t(_Struct):
    __slots__ = ('Y1', 'y0', 'y0_orig', 'ytmp', 'dfdy', 'dfdt', 'y_onestep', 'p')

    def __init__(self, Y1=None, y0=None, y0_orig=None, ytmp=None, dfdy=None, dfdt=None, y_onestep=None, p=None):
        self.Y1 = Y1
        self.y0 = y0
        self.y0_orig = y0_orig
        self.ytmp = ytmp
        self.dfdy = dfdy
        self.dfdt = dfdt
        self.y_onestep = y_onestep
        self.p = p

    def copy(self):
        return rk2simp_state_t(self.Y1, self.y0, self.y0_orig, self.ytmp, self.dfdy, self.dfdt, self.y_onestep, self.p)

def rk2simp_alloc(dim):
    state = rk2simp_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk2simp_state', 8)
        return None
    state.Y1 = ([0.0] * dim, 0)
    if state.Y1 is None:
        gsl_error('failed to allocate space for Y1', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    state.y0_orig = ([0.0] * dim, 0)
    if state.y0_orig is None:
        gsl_error('failed to allocate space for y0_orig', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.dfdy = ([0.0] * (dim * dim), 0)
    if state.dfdy is None:
        gsl_error('failed to allocate space for dfdy', 8)
        return None
    state.dfdt = ([0.0] * dim, 0)
    if state.dfdt is None:
        gsl_error('failed to allocate space for dfdt', 8)
        return None
    state.y_onestep = ([0.0] * dim, 0)
    if state.y_onestep is None:
        gsl_error('failed to allocate space for y_onestep', 8)
        return None
    state.p = gsl_permutation_alloc(dim)
    if state.p is None:
        gsl_error('failed to allocate space for p', 8)
        return None
    return state

def rk2simp_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    y0 = state.y0
    y0_b, y0_o = y0 or _N
    Y1 = state.Y1
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    ps = [0]
    J = gsl_matrix_view_array(state.dfdy, dim, dim)
    s = sys.jacobian(t, y0, state.dfdy, state.dfdt, sys.params)
    if s != 0:
        return s
    gsl_matrix_scale(J.matrix, -h / 2.0)
    gsl_matrix_add_diagonal(J.matrix, 1.0)
    s += gsl_linalg_LU_decomp(J.matrix, state.p, (ps, 0))
    if s != 0:
        return 5
    s = sys.function(t + 0.5 * h, y0, ytmp, sys.params)
    if s != 0:
        return s
    y0_view = gsl_vector_const_view_array(y0, dim)
    ytmp_view = gsl_vector_view_array(ytmp, dim)
    Y1_view = gsl_vector_view_array(Y1, dim)
    s = gsl_linalg_LU_solve(J.matrix, state.p, ytmp_view.vector, Y1_view.vector)
    gsl_vector_scale(Y1_view.vector, 0.5 * h)
    gsl_vector_add(Y1_view.vector, y0_view.vector)
    s = sys.function(t + 0.5 * h, Y1, ytmp, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        y_b[y_o + i] = y0_b[y0_o + i] + h * ytmp_b[ytmp_o + i]
    return s

def rk2simp_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk2simp_state_t)
    y0 = state.y0
    y0_orig = state.y0_orig
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    _cpy(y0, y, dim)
    _cpy(y0_orig, y, dim)
    _cpy(y_onestep, y, dim)
    s = rk2simp_step(y_onestep, state, h, t, dim, sys)
    if s != 0:
        return s
    s = rk2simp_step(y, state, h / 2.0, t, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    _cpy(y0, y, dim)
    s = rk2simp_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0_orig, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * (y_b[y_o + i] - y_onestep_b[y_onestep_o + i]) / 3.0
    return 0

def rk2simp_reset(vstate, dim):
    state = _ps(vstate, rk2simp_state_t)
    _fill(state.Y1, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.y0_orig, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    _fill(state.dfdt, dim * dim, 0.0)
    _fill(state.dfdt, dim, 0.0)
    _fill(state.y_onestep, dim, 0.0)
    return 0

def rk2simp_order(vstate):
    state = _ps(vstate, rk2simp_state_t)
    state = None
    return 2

def rk2simp_free(vstate):
    state = _ps(vstate, rk2simp_state_t)
    gsl_permutation_free(state.p)
rk2simp_type = gsl_odeiv_step_type('rk2simp', 0, 1, rk2simp_alloc, rk2simp_apply, rk2simp_reset, rk2simp_order, rk2simp_free)
gsl_odeiv_step_rk2simp = rk2simp_type
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.oper import gsl_matrix_add_diagonal, gsl_matrix_scale
from ..matrix.view import gsl_matrix_view_array
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.oper import gsl_vector_add, gsl_vector_scale
from ..vector.view import gsl_vector_const_view_array, gsl_vector_view_array
