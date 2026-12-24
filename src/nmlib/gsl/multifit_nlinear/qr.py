"""Translated from multifit_nlinear/qr.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multifit_nlinear_solver, gsl_multifit_nlinear_trust_state

class qr_state_t(_Struct):
    __slots__ = ('p', 'QR', 'tau_Q', 'T', 'perm', 'rank', 'residual', 'qtf', 'workn', 'workp', 'work3p', 'mu')

    def __init__(self, p=0, QR=None, tau_Q=None, T=None, perm=None, rank=0, residual=None, qtf=None, workn=None, workp=None, work3p=None, mu=0.0):
        self.p = p
        self.QR = QR
        self.tau_Q = tau_Q
        self.T = T
        self.perm = perm
        self.rank = rank
        self.residual = residual
        self.qtf = qtf
        self.workn = workn
        self.workp = workp
        self.work3p = work3p
        self.mu = mu

    def copy(self):
        return qr_state_t(self.p, self.QR, self.tau_Q, self.T, self.perm, self.rank, self.residual, self.qtf, self.workn, self.workp, self.work3p, self.mu)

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

def qrsolv(r, p, lambda_, diag, qtb, S, x, work):
    n = r.size2
    for j in range(n):
        rjj = r.data[0][r.data[1] + j * r.tda + j]
        qtbj = qtb.data[0][qtb.data[1] + j * qtb.stride]
        for i in range(j + 1, n):
            rji = r.data[0][r.data[1] + j * r.tda + i]
            gsl_matrix_set(S, i, j, rji)
        gsl_vector_set(x, j, rjj)
        gsl_vector_set(work, j, qtbj)
    else:
        j = max(0, n)
    for j in range(n):
        pj = p.data[0][p.data[1] + j]
        diagpj = lambda_ * diag.data[0][diag.data[1] + pj * diag.stride]
        if diagpj == 0.0:
            continue
        gsl_matrix_set(S, j, j, diagpj)
        for k in range(j + 1, n):
            gsl_matrix_set(S, k, k, 0.0)
        qtbpj = 0.0
        for k in range(j, n):
            wk = work.data[0][work.data[1] + k * work.stride]
            rkk = r.data[0][r.data[1] + k * r.tda + k]
            skk = S.data[0][S.data[1] + k * S.tda + k]
            if skk == 0.0:
                continue
            if abs(rkk) < abs(skk):
                cotangent = rkk / skk if skk else _fdiv(rkk, skk)
                sine = _fdiv(0.5, _sqrt(0.25 + 0.25 * cotangent * cotangent))
                cosine = sine * cotangent
            else:
                tangent = skk / rkk if rkk else _fdiv(skk, rkk)
                cosine = _fdiv(0.5, _sqrt(0.25 + 0.25 * tangent * tangent))
                sine = cosine * tangent
            new_rkk = cosine * rkk + sine * skk
            new_wk = cosine * wk + sine * qtbpj
            qtbpj = -sine * wk + cosine * qtbpj
            gsl_matrix_set(r, k, k, new_rkk)
            gsl_matrix_set(S, k, k, new_rkk)
            gsl_vector_set(work, k, new_wk)
            for i in range(k + 1, n):
                sik = S.data[0][S.data[1] + i * S.tda + k]
                sii = S.data[0][S.data[1] + i * S.tda + i]
                new_sik = cosine * sik + sine * sii
                new_sii = -sine * sik + cosine * sii
                gsl_matrix_set(S, i, k, new_sik)
                gsl_matrix_set(S, i, i, new_sii)
        xj = x.data[0][x.data[1] + j * x.stride]
        gsl_matrix_set(r, j, j, xj)
    else:
        j = max(0, n)
    nsing = n
    for j in range(n):
        sjj = S.data[0][S.data[1] + j * S.tda + j]
        if sjj == 0.0:
            nsing = j
            break
    else:
        j = max(0, n)
    for j in range(nsing, n):
        gsl_vector_set(work, j, 0.0)
    else:
        j = max(nsing, n)
    for k in range(nsing):
        sum = 0.0
        j = nsing - 1 - k & 18446744073709551615
        for i in range(j + 1, nsing):
            sum += S.data[0][S.data[1] + i * S.tda + j] * work.data[0][work.data[1] + i * work.stride]
        wj = work.data[0][work.data[1] + j * work.stride]
        sjj = S.data[0][S.data[1] + j * S.tda + j]
        gsl_vector_set(work, j, (wj - sum) / sjj if sjj else _fdiv(wj - sum, sjj))
    for j in range(n):
        pj = p.data[0][p.data[1] + j]
        wj = work.data[0][work.data[1] + j * work.stride]
        gsl_vector_set(x, pj, wj)
    else:
        j = max(0, n)
    return 0

def qr_alloc(n, p):
    state = qr_state_t()
    if state is None:
        gsl_error('failed to allocate qr state', 8)
        return None
    state.QR = gsl_matrix_alloc(n, p)
    if state.QR is None:
        gsl_error('failed to allocate space for QR', 8)
        return None
    state.tau_Q = gsl_vector_alloc(p)
    if state.tau_Q is None:
        gsl_error('failed to allocate space for tau_Q', 8)
        return None
    state.T = gsl_matrix_alloc(p, p)
    if state.T is None:
        gsl_error('failed to allocate space for T', 8)
        return None
    state.qtf = gsl_vector_alloc(n)
    if state.qtf is None:
        gsl_error('failed to allocate space for qtf', 8)
        return None
    state.residual = gsl_vector_alloc(n)
    if state.residual is None:
        gsl_error('failed to allocate space for residual', 8)
        return None
    state.perm = gsl_permutation_calloc(p)
    if state.perm is None:
        gsl_error('failed to allocate space for perm', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
        return None
    state.work3p = gsl_vector_alloc(3 * p)
    if state.work3p is None:
        gsl_error('failed to allocate space for work3p', 8)
        return None
    state.p = p
    state.mu = 0.0
    state.rank = 0
    return state

def qr_free(vstate):
    state = _ps(vstate, qr_state_t)
    if state.QR is not None:
        gsl_matrix_free(state.QR)
    if state.tau_Q is not None:
        gsl_vector_free(state.tau_Q)
    if state.T is not None:
        gsl_matrix_free(state.T)
    if state.qtf is not None:
        gsl_vector_free(state.qtf)
    if state.residual is not None:
        gsl_vector_free(state.residual)
    if state.perm is not None:
        gsl_permutation_free(state.perm)
    if state.workn is not None:
        gsl_vector_free(state.workn)
    if state.workp is not None:
        gsl_vector_free(state.workp)
    if state.work3p is not None:
        gsl_vector_free(state.work3p)

def qr_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, qr_state_t)
    signum = [0]
    gsl_matrix_memcpy(state.QR, trust_state.J)
    gsl_linalg_QRPT_decomp(state.QR, state.tau_Q, state.perm, (signum, 0), state.workp)
    return 0

def qr_presolve(mu, vtrust_state, vstate):
    state = _ps(vstate, qr_state_t)
    state.mu = mu
    return 0

def qr_solve(f, x, vtrust_state, vstate):
    state = _ps(vstate, qr_state_t)
    if state.mu == 0.0:
        rank = gsl_linalg_QRPT_rank(state.QR, -1.0)
        status = gsl_linalg_QRPT_lssolve2(state.QR, state.tau_Q, state.perm, f, rank, x, state.residual)
    else:
        trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
        sqrt_mu = _sqrt(state.mu)
        gsl_vector_memcpy(state.qtf, f)
        gsl_linalg_QR_QTvec(state.QR, state.tau_Q, state.qtf)
        status = qrsolv(state.QR, state.perm, sqrt_mu, trust_state.diag, state.qtf, state.T, x, state.workn)
    gsl_vector_scale(x, -1.0)
    return status

def qr_rcond(rcond, vstate):
    state = _ps(vstate, qr_state_t)
    status = gsl_linalg_QRPT_rcond(state.QR, rcond, state.work3p)
    return status
qr_type = gsl_multifit_nlinear_solver('qr', qr_alloc, qr_init, qr_presolve, qr_solve, qr_rcond, qr_free)
gsl_multifit_nlinear_solver_qr = qr_type
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..linalg.qrpt import gsl_linalg_QRPT_decomp, gsl_linalg_QRPT_lssolve2, gsl_linalg_QRPT_rank, gsl_linalg_QRPT_rcond
from ..linalg.qr import gsl_linalg_QR_QTvec
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..permutation.inline import gsl_permutation_get
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_scale
