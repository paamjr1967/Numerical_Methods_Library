"""Translated from ode-initval2/rk4imp.c of the GNU Scientific Library 2.9.
Copyright (C) 2009, 2010 Tuomo Keskitalo
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _Struct, _cpy, _fdiv, _fill, _pow, _ps, _sqrt
from .._types import gsl_odeiv2_step_type

class modnewton1_state_t(_Struct):
    __slots__ = ('IhAJ', 'p', 'dYk', 'dScal', 'Yk', 'fYk', 'rhs', 'eeta_prev')

    def __init__(self, IhAJ=None, p=None, dYk=None, dScal=None, Yk=None, fYk=None, rhs=None, eeta_prev=0.0):
        self.IhAJ = IhAJ
        self.p = p
        self.dYk = dYk
        self.dScal = dScal
        self.Yk = Yk
        self.fYk = fYk
        self.rhs = rhs
        self.eeta_prev = eeta_prev

    def copy(self):
        return modnewton1_state_t(self.IhAJ, self.p, self.dYk, self.dScal, self.Yk, self.fYk, self.rhs, self.eeta_prev)

class rk4imp_state_t(_Struct):
    __slots__ = ('A', 'y_onestep', 'y_twostep', 'ytmp', 'y_save', 'YZ', 'fYZ', 'dfdy', 'dfdt', 'esol', 'errlev', 'driver')

    def __init__(self, A=None, y_onestep=None, y_twostep=None, ytmp=None, y_save=None, YZ=None, fYZ=None, dfdy=None, dfdt=None, esol=None, errlev=None, driver=None):
        self.A = A
        self.y_onestep = y_onestep
        self.y_twostep = y_twostep
        self.ytmp = ytmp
        self.y_save = y_save
        self.YZ = YZ
        self.fYZ = fYZ
        self.dfdy = dfdy
        self.dfdt = dfdt
        self.esol = esol
        self.errlev = errlev
        self.driver = driver

    def copy(self):
        return rk4imp_state_t(self.A, self.y_onestep, self.y_twostep, self.ytmp, self.y_save, self.YZ, self.fYZ, self.dfdy, self.dfdt, self.esol, self.errlev, self.driver)
_rk4imp_apply_b = [0.5, 0.5]
_rk4imp_apply_c = [0.21132486540518713, 0.7886751345948128]

def rksubs(y, h, y0, fY, b, stage, dim):
    y_b, y_o = y or _N
    y0_b, y0_o = y0 or _N
    fY_b, fY_o = fY or _N
    b_b, b_o = b or _N
    for i in range(dim):
        y_b[y_o + i] = 0.0
        for j in range(stage):
            y_b[y_o + i] += b_b[b_o + j] * fY_b[fY_o + (j * dim + i)]
    for i in range(dim):
        y_b[y_o + i] *= h
        y_b[y_o + i] += y0_b[y0_o + i]
    return 0

def modnewton1_alloc(dim, stage):
    state = modnewton1_state_t()
    if state is None:
        gsl_error('failed to allocate space for modnewton1_state_t', 8)
        return None
    state.IhAJ = gsl_matrix_alloc(dim * stage, dim * stage)
    if state.IhAJ is None:
        gsl_error('failed to allocate space for IhAJ', 8)
        return None
    state.p = gsl_permutation_alloc(dim * stage)
    if state.p is None:
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for p', 8)
        return None
    state.dYk = gsl_vector_alloc(dim * stage)
    if state.dYk is None:
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for dYk', 8)
        return None
    state.dScal = gsl_vector_alloc(dim * stage)
    if state.dScal is None:
        gsl_vector_free(state.dYk)
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for dScal', 8)
        return None
    state.Yk = ([0.0] * (dim * stage), 0)
    if state.Yk is None:
        gsl_vector_free(state.dScal)
        gsl_vector_free(state.dYk)
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for Yk', 8)
        return None
    state.fYk = ([0.0] * (dim * stage), 0)
    if state.fYk is None:
        gsl_vector_free(state.dScal)
        gsl_vector_free(state.dYk)
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for Yk', 8)
        return None
    state.rhs = gsl_vector_alloc(dim * stage)
    if state.rhs is None:
        gsl_vector_free(state.dScal)
        gsl_vector_free(state.dYk)
        gsl_permutation_free(state.p)
        gsl_matrix_free(state.IhAJ)
        gsl_error('failed to allocate space for rhs', 8)
        return None
    state.eeta_prev = 1.7976931348623157e+308
    return state

def modnewton1_init(vstate, A, h, dfdy, sys):
    state = _ps(vstate, modnewton1_state_t)
    IhAJ = state.IhAJ
    p = state.p
    dim = sys.dimension
    stage = A.size1
    state.eeta_prev = 1.7976931348623157e+308
    for i in range(dim):
        for j in range(dim):
            for k in range(stage):
                for m in range(stage):
                    x = dim * k + i
                    y = dim * m + j
                    if x != y:
                        gsl_matrix_set(IhAJ, x, y, -h * A.data[0][A.data[1] + k * A.tda + m] * dfdy.data[0][dfdy.data[1] + i * dfdy.tda + j])
                    else:
                        gsl_matrix_set(IhAJ, x, y, 1.0 - h * A.data[0][A.data[1] + k * A.tda + m] * dfdy.data[0][dfdy.data[1] + i * dfdy.tda + j])
    signum = [0]
    s = gsl_linalg_LU_decomp(IhAJ, p, (signum, 0))
    if s != 0:
        return s
    return 0

def modnewton1_solve(vstate, A, c, t, h, y0, sys, YZ, errlev):
    c_b, c_o = c or _N
    y0_b, y0_o = y0 or _N
    YZ_b, YZ_o = YZ or _N
    errlev_b, errlev_o = errlev or _N
    state = _ps(vstate, modnewton1_state_t)
    IhAJ = state.IhAJ
    p = state.p
    dYk = state.dYk
    Yk = state.Yk
    Yk_b, Yk_o = Yk or _N
    fYk = state.fYk
    fYk_b, fYk_o = fYk or _N
    rhs = state.rhs
    eeta_prev = (_Field(state, 'eeta_prev'), 0)
    dScal = state.dScal
    dim = sys.dimension
    stage = A.size1
    status = -2
    gsl_vector_set_zero(dYk)
    for j in range(stage):
        for m in range(dim):
            Yk_b[Yk_o + (j * dim + m)] = y0_b[y0_o + m]
    iter = 0
    max_iter = 7
    dScal_norm = 0.0
    dScal_norm_prev = 0.0
    while status == -2 and iter < max_iter:
        iter += 1
        for j in range(stage):
            for m in range(dim):
                Yk_b[Yk_o + (j * dim + m)] += dYk.data[0][dYk.data[1] + (j * dim + m) * dYk.stride]
            s = sys.function(t + c_b[c_o + j] * h, (Yk_b, Yk_o + j * dim), (fYk_b, fYk_o + j * dim), sys.params)
            if s != 0:
                return s
        for j in range(stage):
            for m in range(dim):
                sum = 0.0
                for n in range(stage):
                    sum += A.data[0][A.data[1] + j * A.tda + n] * fYk_b[fYk_o + (n * dim + m)]
                gsl_vector_set(rhs, j * dim + m, -1.0 * Yk_b[Yk_o + (j * dim + m)] + y0_b[y0_o + m] + h * sum)
        s = gsl_linalg_LU_solve(IhAJ, p, rhs, dYk)
        if s != 0:
            return s
        eeta_k = 0.0
        for j in range(stage):
            for m in range(dim):
                gsl_vector_set(dScal, j * dim + m, _fdiv(dYk.data[0][dYk.data[1] + (j * dim + m) * dYk.stride], errlev_b[errlev_o + m]))
        dScal_norm_prev = dScal_norm
        dScal_norm = gsl_blas_dnrm2(dScal)
        theta_k = dScal_norm / dScal_norm_prev if dScal_norm_prev else _fdiv(dScal_norm, dScal_norm_prev)
        if iter > 1:
            if theta_k >= 1.0:
                return -1
            eeta_k = _fdiv(theta_k, 1.0 - theta_k)
        else:
            eeta_k = _pow(eeta_prev[0][eeta_prev[1]] if eeta_prev[0][eeta_prev[1]] > 2.220446049250313e-16 else 2.220446049250313e-16, 0.8)
        eeta_prev[0][eeta_prev[1]] = eeta_k
        if eeta_k * dScal_norm < 1.0:
            status = 0
    if status != 0:
        return -1
    else:
        for j in range(stage):
            for m in range(dim):
                YZ_b[YZ_o + (j * dim + m)] = Yk_b[Yk_o + (j * dim + m)] + dYk.data[0][dYk.data[1] + (j * dim + m) * dYk.stride]
        return status

def modnewton1_free(vstate):
    state = _ps(vstate, modnewton1_state_t)
    gsl_vector_free(state.rhs)
    gsl_vector_free(state.dScal)
    gsl_vector_free(state.dYk)
    gsl_permutation_free(state.p)
    gsl_matrix_free(state.IhAJ)

def rk4imp_alloc(dim):
    state = rk4imp_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk4imp_state', 8)
        return None
    state.A = gsl_matrix_alloc(2, 2)
    if state.A is None:
        gsl_error('failed to allocate space for A', 8)
        return None
    state.y_onestep = ([0.0] * dim, 0)
    if state.y_onestep is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for y_onestep', 8)
        return None
    state.y_twostep = ([0.0] * dim, 0)
    if state.y_twostep is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for y_onestep', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.y_save = ([0.0] * dim, 0)
    if state.y_save is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for y_save', 8)
        return None
    state.YZ = ([0.0] * (dim * 2), 0)
    if state.YZ is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for YZ', 8)
        return None
    state.fYZ = ([0.0] * (dim * 2), 0)
    if state.fYZ is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for fYZ', 8)
        return None
    state.dfdt = ([0.0] * dim, 0)
    if state.dfdt is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for dfdt', 8)
        return None
    state.dfdy = gsl_matrix_alloc(dim, dim)
    if state.dfdy is None:
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for dfdy', 8)
        return None
    state.esol = _ps(modnewton1_alloc(dim, 2), modnewton1_state_t)
    if state.esol is None:
        gsl_matrix_free(state.dfdy)
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for esol', 8)
        return None
    state.errlev = ([0.0] * dim, 0)
    if state.errlev is None:
        modnewton1_free(state.esol)
        gsl_matrix_free(state.dfdy)
        gsl_matrix_free(state.A)
        gsl_error('failed to allocate space for errlev', 8)
        return None
    state.driver = None
    return state

def rk4imp_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    dydt_in_b, dydt_in_o = dydt_in or _N
    state = _ps(vstate, rk4imp_state_t)
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    y_twostep = state.y_twostep
    y_twostep_b, y_twostep_o = y_twostep or _N
    ytmp = state.ytmp
    y_save = state.y_save
    YZ = state.YZ
    YZ_b, YZ_o = YZ or _N
    fYZ = state.fYZ
    fYZ_b, fYZ_o = fYZ or _N
    dfdy = state.dfdy
    dfdt = state.dfdt
    errlev = state.errlev
    errlev_b, errlev_o = errlev or _N
    esol = state.esol
    A = state.A
    gsl_matrix_set(A, 0, 0, 0.25)
    gsl_matrix_set(A, 0, 1, (3.0 - 2.0 * _sqrt(3.0)) / 12.0)
    gsl_matrix_set(A, 1, 0, (3.0 + 2.0 * _sqrt(3.0)) / 12.0)
    gsl_matrix_set(A, 1, 1, 0.25)
    if esol is None:
        gsl_error('no non-linear equation solver speficied', 4)
        return 4
    if state.driver is None:
        return 3
    else:
        for i in range(dim):
            if dydt_in is not None:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i], dydt_in_b[dydt_in_o + i], h, i, (errlev_b, errlev_o + i))
            else:
                gsl_odeiv2_control_errlevel(state.driver.c, y_b[y_o + i], 0.0, h, i, (errlev_b, errlev_o + i))
    s = sys.jacobian(t, y, dfdy.data, dfdt, sys.params)
    if s != 0:
        return s
    s = modnewton1_init(esol, A, h, dfdy, sys)
    if s != 0:
        return s
    s = modnewton1_solve(esol, A, (_rk4imp_apply_c, 0), t, h, y, sys, YZ, errlev)
    if s != 0:
        return s
    for j in range(2):
        s = sys.function(t + _rk4imp_apply_c[j] * h, (YZ_b, YZ_o + j * dim), (fYZ_b, fYZ_o + j * dim), sys.params)
        if s != 0:
            return s
    s = rksubs(y_onestep, h, y, fYZ, (_rk4imp_apply_b, 0), 2, dim)
    if s != 0:
        return s
    s = modnewton1_init(esol, A, h / 2.0, dfdy, sys)
    if s != 0:
        return s
    s = modnewton1_solve(esol, A, (_rk4imp_apply_c, 0), t, h / 2.0, y, sys, YZ, errlev)
    if s != 0:
        return s
    for j in range(2):
        s = sys.function(t + _rk4imp_apply_c[j] * h / 2.0, (YZ_b, YZ_o + j * dim), (fYZ_b, fYZ_o + j * dim), sys.params)
        if s != 0:
            return s
    s = rksubs(ytmp, h / 2.0, y, fYZ, (_rk4imp_apply_b, 0), 2, dim)
    if s != 0:
        return s
    _cpy(y_save, y, dim)
    s = modnewton1_solve(esol, A, (_rk4imp_apply_c, 0), t + h / 2.0, h / 2.0, ytmp, sys, YZ, errlev)
    if s != 0:
        return s
    for j in range(2):
        s = sys.function(t + h / 2.0 + _rk4imp_apply_c[j] * h / 2.0, (YZ_b, YZ_o + j * dim), (fYZ_b, fYZ_o + j * dim), sys.params)
        if s != 0:
            return s
    s = rksubs(y_twostep, h / 2.0, ytmp, fYZ, (_rk4imp_apply_b, 0), 2, dim)
    if s != 0:
        _cpy(y, y_save, dim)
        return s
    _cpy(y, y_twostep, dim)
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * abs(y_twostep_b[y_twostep_o + i] - y_onestep_b[y_onestep_o + i]) / 15.0
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y_save, dim)
            return s
    return 0

def rk4imp_set_driver(vstate, d):
    state = _ps(vstate, rk4imp_state_t)
    state.driver = d
    return 0

def rk4imp_reset(vstate, dim):
    state = _ps(vstate, rk4imp_state_t)
    _fill(state.y_onestep, dim, 0.0)
    _fill(state.y_twostep, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    _fill(state.y_save, dim, 0.0)
    _fill(state.YZ, dim * 2, 0.0)
    _fill(state.fYZ, dim * 2, 0.0)
    return 0

def rk4imp_order(vstate):
    state = _ps(vstate, rk4imp_state_t)
    state = None
    return 4

def rk4imp_free(vstate):
    state = _ps(vstate, rk4imp_state_t)
    modnewton1_free(state.esol)
    gsl_matrix_free(state.dfdy)
    gsl_matrix_free(state.A)
rk4imp_type = gsl_odeiv2_step_type('rk4imp', 1, 1, rk4imp_alloc, rk4imp_apply, rk4imp_set_driver, rk4imp_reset, rk4imp_order, rk4imp_free)
gsl_odeiv2_step_rk4imp = rk4imp_type
from ..blas.blas import gsl_blas_dnrm2
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..ode_initval2.control import gsl_odeiv2_control_errlevel
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
