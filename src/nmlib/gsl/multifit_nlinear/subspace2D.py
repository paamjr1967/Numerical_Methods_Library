"""Translated from multifit_nlinear/subspace2D.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import _gsl_vector_view, gsl_multifit_nlinear_parameters, gsl_multifit_nlinear_trs, gsl_multifit_nlinear_trust_state

class subspace2D_state_t(_Struct):
    __slots__ = ('n', 'p', 'dx_gn', 'dx_sd', 'norm_Dgn', 'norm_Dsd', 'workp', 'workn', 'W', 'JQ', 'tau', 'subg', 'subB', 'perm', 'trB', 'detB', 'normg', 'term0', 'term1', 'rank', 'poly_p', 'params')

    def __init__(self, n=0, p=0, dx_gn=None, dx_sd=None, norm_Dgn=0.0, norm_Dsd=0.0, workp=None, workn=None, W=None, JQ=None, tau=None, subg=None, subB=None, perm=None, trB=0.0, detB=0.0, normg=0.0, term0=0.0, term1=0.0, rank=0, poly_p=None, params=None):
        self.n = n
        self.p = p
        self.dx_gn = dx_gn
        self.dx_sd = dx_sd
        self.norm_Dgn = norm_Dgn
        self.norm_Dsd = norm_Dsd
        self.workp = workp
        self.workn = workn
        self.W = W
        self.JQ = JQ
        self.tau = tau
        self.subg = subg
        self.subB = subB
        self.perm = perm
        self.trB = trB
        self.detB = detB
        self.normg = normg
        self.term0 = term0
        self.term1 = term1
        self.rank = rank
        self.poly_p = poly_p
        self.params = gsl_multifit_nlinear_parameters() if params is None else params

    def copy(self):
        return subspace2D_state_t(self.n, self.p, self.dx_gn, self.dx_sd, self.norm_Dgn, self.norm_Dsd, self.workp, self.workn, self.W, self.JQ, self.tau, self.subg, self.subB, self.perm, self.trB, self.detB, self.normg, self.term0, self.term1, self.rank, self.poly_p, self.params.copy())

def scaled_enorm(d, f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        di = d.data[0][d.data[1] + i * d.stride]
        u = di * fi
        e2 += u * u
    return _sqrt(e2)

def scaled_addition(alpha, x, beta, y, z):
    N = z.size
    for i in range(N):
        xi = x.data[0][x.data[1] + i * x.stride]
        yi = y.data[0][y.data[1] + i * y.stride]
        gsl_vector_set(z, i, alpha * xi + beta * yi)

def quadratic_preduction(f, J, dx, work):
    n = f.size
    normf = gsl_blas_dnrm2(f)
    gsl_blas_dgemv(111, 1.0 / normf if normf else _fdiv(1.0, normf), J, dx, 0.0, work)
    norm_beta = gsl_blas_dnrm2(work)
    pred_reduction = -norm_beta * norm_beta
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        betai = work.data[0][work.data[1] + i * work.stride]
        pred_reduction -= 2.0 * (fi / normf if normf else _fdiv(fi, normf)) * betai
    return pred_reduction

def subspace2D_alloc(params, n, p):
    par = _ps(params, gsl_multifit_nlinear_parameters)
    state = subspace2D_state_t()
    if state is None:
        gsl_error('failed to allocate subspace2D state', 8)
        return None
    state.dx_gn = gsl_vector_alloc(p)
    if state.dx_gn is None:
        gsl_error('failed to allocate space for dx_gn', 8)
        return None
    state.dx_sd = gsl_vector_alloc(p)
    if state.dx_sd is None:
        gsl_error('failed to allocate space for dx_sd', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.W = gsl_matrix_alloc(p, 2)
    if state.W is None:
        gsl_error('failed to allocate space for W', 8)
        return None
    state.JQ = gsl_matrix_alloc(n, p)
    if state.JQ is None:
        gsl_error('failed to allocate space for JQ', 8)
        return None
    state.tau = gsl_vector_alloc(2)
    if state.tau is None:
        gsl_error('failed to allocate space for tau', 8)
        return None
    state.subg = gsl_vector_alloc(2)
    if state.subg is None:
        gsl_error('failed to allocate space for subg', 8)
        return None
    state.subB = gsl_matrix_alloc(2, 2)
    if state.subB is None:
        gsl_error('failed to allocate space for subB', 8)
        return None
    state.perm = gsl_permutation_alloc(2)
    if state.perm is None:
        gsl_error('failed to allocate space for perm', 8)
        return None
    state.poly_p = gsl_poly_complex_workspace_alloc(5)
    if state.poly_p is None:
        gsl_error('failed to allocate space for poly workspace', 8)
        return None
    state.n = n
    state.p = p
    state.rank = 0
    state.params._set(par)
    return state

def subspace2D_free(vstate):
    state = _ps(vstate, subspace2D_state_t)
    if state.dx_gn is not None:
        gsl_vector_free(state.dx_gn)
    if state.dx_sd is not None:
        gsl_vector_free(state.dx_sd)
    if state.workp is not None:
        gsl_vector_free(state.workp)
    if state.workn is not None:
        gsl_vector_free(state.workn)
    if state.W is not None:
        gsl_matrix_free(state.W)
    if state.JQ is not None:
        gsl_matrix_free(state.JQ)
    if state.tau is not None:
        gsl_vector_free(state.tau)
    if state.subg is not None:
        gsl_vector_free(state.subg)
    if state.subB is not None:
        gsl_matrix_free(state.subB)
    if state.perm is not None:
        gsl_permutation_free(state.perm)
    if state.poly_p is not None:
        gsl_poly_complex_workspace_free(state.poly_p)

def subspace2D_init(vtrust_state, vstate):
    return 0

def subspace2D_preloop(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, subspace2D_state_t)
    v = _gsl_vector_view()
    work_data = [0.0] * 2
    work = gsl_vector_view_array((work_data, 0), 2)
    signum = [0]
    status = subspace2D_calc_gn(trust_state, state.dx_gn)
    if status:
        return status
    status = subspace2D_calc_sd(trust_state, state.dx_sd, state)
    if status:
        return status
    state.norm_Dgn = scaled_enorm(trust_state.diag, state.dx_gn)
    state.norm_Dsd = scaled_enorm(trust_state.diag, state.dx_sd)
    v = gsl_matrix_column(state.W, 0)
    gsl_vector_memcpy(v.vector, state.dx_sd)
    gsl_vector_mul(v.vector, trust_state.diag)
    if state.norm_Dsd != 0.0:
        gsl_vector_scale(v.vector, 1.0 / state.norm_Dsd if state.norm_Dsd else _fdiv(1.0, state.norm_Dsd))
    v = gsl_matrix_column(state.W, 1)
    gsl_vector_memcpy(v.vector, state.dx_gn)
    gsl_vector_mul(v.vector, trust_state.diag)
    if state.norm_Dgn != 0.0:
        gsl_vector_scale(v.vector, 1.0 / state.norm_Dgn if state.norm_Dgn else _fdiv(1.0, state.norm_Dgn))
    gsl_linalg_QRPT_decomp(state.W, state.tau, state.perm, (signum, 0), work.vector)
    state.rank = gsl_linalg_QRPT_rank(state.W, -1.0)
    if state.rank == 2:
        p = state.p
        JQ = gsl_matrix_submatrix(state.JQ, 0, 0, state.n, 2 if 2 < p else p)
        gsl_vector_memcpy(state.workp, trust_state.g)
        gsl_vector_div(state.workp, trust_state.diag)
        gsl_linalg_QR_QTvec(state.W, state.tau, state.workp)
        g0 = state.workp.data[0][state.workp.data[1] + 0 * state.workp.stride]
        g1 = state.workp.data[0][state.workp.data[1] + 1 * state.workp.stride]
        gsl_vector_set(state.subg, 0, g0)
        gsl_vector_set(state.subg, 1, g1)
        gsl_matrix_memcpy(state.JQ, trust_state.J)
        for i in range(p):
            c = gsl_matrix_column(state.JQ, i)
            di = trust_state.diag.data[0][trust_state.diag.data[1] + i * trust_state.diag.stride]
            gsl_vector_scale(c.vector, 1.0 / di if di else _fdiv(1.0, di))
        gsl_linalg_QR_matQ(state.W, state.tau, state.JQ)
        gsl_blas_dsyrk(122, 112, 1.0, JQ.matrix, 0.0, state.subB)
        B00 = state.subB.data[0][state.subB.data[1] + 0 * state.subB.tda + 0]
        B10 = state.subB.data[0][state.subB.data[1] + 1 * state.subB.tda + 0]
        B11 = state.subB.data[0][state.subB.data[1] + 1 * state.subB.tda + 1]
        state.trB = B00 + B11
        state.detB = B00 * B11 - B10 * B10
        state.normg = gsl_blas_dnrm2(state.subg)
        state.term0 = (B10 * B10 + B11 * B11) * g0 * g0 - 2.0 * B10 * (B00 + B11) * g0 * g1 + (B00 * B00 + B10 * B10) * g1 * g1
        state.term1 = B11 * g0 * g0 + g1 * (B00 * g1 - 2.0 * B10 * g0)
    return 0

def subspace2D_step(vtrust_state, delta, dx, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, subspace2D_state_t)
    if state.norm_Dgn <= delta:
        gsl_vector_memcpy(dx, state.dx_gn)
    elif state.rank < 2:
        gsl_vector_memcpy(dx, state.dx_sd)
        gsl_vector_scale(dx, delta / state.norm_Dsd if state.norm_Dsd else _fdiv(delta, state.norm_Dsd))
    else:
        delta_sq = delta * delta
        u = state.normg / delta if delta else _fdiv(state.normg, delta)
        a = [0.0] * 5
        z = [0.0] * 8
        a[0] = state.detB * state.detB - (state.term0 / delta_sq if delta_sq else _fdiv(state.term0, delta_sq))
        a[1] = 2.0 * state.detB * state.trB - (2.0 * state.term1 / delta_sq if delta_sq else _fdiv(2.0 * state.term1, delta_sq))
        a[2] = state.trB * state.trB + 2.0 * state.detB - u * u
        a[3] = 2.0 * state.trB
        a[4] = 1.0
        status = gsl_poly_complex_solve((a, 0), 5, state.poly_p, (z, 0))
        if status == 0:
            min_ = 0.0
            mini = -1
            x_data = [0.0] * 2
            x = gsl_vector_view_array((x_data, 0), 2)
            for i in range(4):
                status = subspace2D_solution(z[2 * i], x.vector, state)
                if status != 0:
                    continue
                normx = gsl_blas_dnrm2(x.vector)
                if normx == 0.0:
                    continue
                gsl_vector_scale(x.vector, delta / normx if normx else _fdiv(delta, normx))
                cost = subspace2D_objective(x.vector, state)
                if mini < 0 or cost < min_:
                    mini = i
                    min_ = cost
            if mini < 0:
                return -1
            else:
                subspace2D_solution(z[2 * mini], x.vector, state)
                gsl_vector_set_zero(dx)
                gsl_vector_set(dx, 0, x.vector.data[0][x.vector.data[1] + 0 * x.vector.stride])
                gsl_vector_set(dx, 1, x.vector.data[0][x.vector.data[1] + 1 * x.vector.stride])
                gsl_linalg_QR_Qvec(state.W, state.tau, dx)
                gsl_vector_div(dx, trust_state.diag)
        else:
            gsl_error('gsl_poly_complex_solve failed', status)
            return status
    return 0

def subspace2D_preduction(vtrust_state, dx, pred, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, subspace2D_state_t)
    pred[0][pred[1]] = quadratic_preduction(trust_state.f, trust_state.J, dx, state.workn)
    return 0

def subspace2D_solution(lambda_, x, state):
    status = 0
    C_data = [0.0] * 4
    C = gsl_matrix_view_array((C_data, 0), 2, 2)
    B00 = state.subB.data[0][state.subB.data[1] + 0 * state.subB.tda + 0]
    B10 = state.subB.data[0][state.subB.data[1] + 1 * state.subB.tda + 0]
    B11 = state.subB.data[0][state.subB.data[1] + 1 * state.subB.tda + 1]
    gsl_matrix_set(C.matrix, 0, 0, B00 + lambda_)
    gsl_matrix_set(C.matrix, 1, 0, B10)
    gsl_matrix_set(C.matrix, 0, 1, B10)
    gsl_matrix_set(C.matrix, 1, 1, B11 + lambda_)
    gsl_linalg_mcholesky_decomp(C.matrix, state.perm, None)
    gsl_linalg_mcholesky_solve(C.matrix, state.perm, state.subg, x)
    gsl_vector_scale(x, -1.0)
    return status

def subspace2D_objective(x, state):
    f = [0.0]
    y_data = [0.0] * 2
    y = gsl_vector_view_array((y_data, 0), 2)
    gsl_vector_memcpy(y.vector, state.subg)
    gsl_blas_dsymv(122, 0.5, state.subB, x, 1.0, y.vector)
    gsl_blas_ddot(x, y.vector, (f, 0))
    return f[0]

def subspace2D_calc_gn(trust_state, dx):
    params = trust_state.params
    status = params.solver.init(trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.presolve(0.0, trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.solve(trust_state.f, dx, trust_state, trust_state.solver_state)
    if status:
        return status
    return 0

def subspace2D_calc_sd(trust_state, dx, state):
    gsl_vector_memcpy(state.workp, trust_state.g)
    gsl_vector_div(state.workp, trust_state.diag)
    norm_Dinvg = gsl_blas_dnrm2(state.workp)
    gsl_vector_div(state.workp, trust_state.diag)
    gsl_blas_dgemv(111, 1.0, trust_state.J, state.workp, 0.0, state.workn)
    norm_JDinv2g = gsl_blas_dnrm2(state.workn)
    u = norm_Dinvg / norm_JDinv2g if norm_JDinv2g else _fdiv(norm_Dinvg, norm_JDinv2g)
    alpha = u * u
    gsl_vector_memcpy(dx, state.workp)
    gsl_vector_scale(dx, -alpha)
    return 0
subspace2D_type = gsl_multifit_nlinear_trs('2D-subspace', subspace2D_alloc, subspace2D_init, subspace2D_preloop, subspace2D_step, subspace2D_preduction, subspace2D_free)
gsl_multifit_nlinear_trs_subspace2D = subspace2D_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dsymv, gsl_blas_dsyrk
from .._err import gsl_error
from ..linalg.qrpt import gsl_linalg_QRPT_decomp, gsl_linalg_QRPT_rank
from ..linalg.qr import gsl_linalg_QR_QTvec, gsl_linalg_QR_Qvec, gsl_linalg_QR_matQ
from ..linalg.mcholesky import gsl_linalg_mcholesky_decomp, gsl_linalg_mcholesky_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.view import gsl_matrix_view_array
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..poly.zsolve import gsl_poly_complex_solve
from ..poly.zsolve_init import gsl_poly_complex_workspace_alloc, gsl_poly_complex_workspace_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.oper import gsl_vector_div, gsl_vector_mul, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.view import gsl_vector_view_array
