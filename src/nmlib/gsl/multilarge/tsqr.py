"""Translated from multilarge/tsqr.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2019, 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_multilarge_linear_type

class tsqr_state_t(_Struct):
    __slots__ = ('p', 'nrows', 'init', 'svd', 'T', 'R', 'QTb', 'work', 'work3', 'multifit_workspace_p')

    def __init__(self, p=0, nrows=0, init=0, svd=0, T=None, R=None, QTb=None, work=None, work3=None, multifit_workspace_p=None):
        self.p = p
        self.nrows = nrows
        self.init = init
        self.svd = svd
        self.T = T
        self.R = R
        self.QTb = QTb
        self.work = work
        self.work3 = work3
        self.multifit_workspace_p = multifit_workspace_p

    def copy(self):
        return tsqr_state_t(self.p, self.nrows, self.init, self.svd, self.T, self.R, self.QTb, self.work, self.work3, self.multifit_workspace_p)

def tsqr_alloc(p):
    if p == 0:
        gsl_error('p must be a positive integer', 4)
        return None
    state = tsqr_state_t()
    if not state is not None:
        gsl_error('failed to allocate tsqr state', 8)
        return None
    state.p = p
    state.nrows = 0
    state.init = 0
    state.R = gsl_matrix_alloc(p, p)
    if state.R is None:
        tsqr_free(state)
        gsl_error('failed to allocate R matrix', 8)
        return None
    state.QTb = gsl_vector_calloc(p + 1)
    if state.QTb is None:
        tsqr_free(state)
        gsl_error('failed to allocate QTb vector', 8)
        return None
    state.T = gsl_matrix_alloc(p, p)
    if state.T is None:
        tsqr_free(state)
        gsl_error('failed to allocate T matrix', 8)
        return None
    state.work = gsl_vector_alloc(p)
    if state.work is None:
        tsqr_free(state)
        gsl_error('failed to allocate workspace vector', 8)
        return None
    state.work3 = gsl_vector_alloc(3 * p)
    if state.work3 is None:
        tsqr_free(state)
        gsl_error('failed to allocate work3 vector', 8)
        return None
    state.multifit_workspace_p = gsl_multifit_linear_alloc(p, p)
    if state.multifit_workspace_p is None:
        tsqr_free(state)
        gsl_error('failed to allocate multifit workspace', 8)
        return None
    return state

def tsqr_free(vstate):
    state = _ps(vstate, tsqr_state_t)
    if state.R is not None:
        gsl_matrix_free(state.R)
    if state.QTb is not None:
        gsl_vector_free(state.QTb)
    if state.T is not None:
        gsl_matrix_free(state.T)
    if state.work is not None:
        gsl_vector_free(state.work)
    if state.work3 is not None:
        gsl_vector_free(state.work3)
    if state.multifit_workspace_p is not None:
        gsl_multifit_linear_free(state.multifit_workspace_p)

def tsqr_reset(vstate):
    state = _ps(vstate, tsqr_state_t)
    gsl_matrix_set_zero(state.R)
    gsl_vector_set_zero(state.QTb)
    state.nrows = 0
    state.init = 0
    state.svd = 0
    return 0

def tsqr_accumulate(A, b, vstate):
    state = _ps(vstate, tsqr_state_t)
    n = A.size1
    p = A.size2
    if p != state.p:
        gsl_error('columns of A do not match workspace', 19)
        return 19
    elif n != b.size:
        gsl_error('A and b have different numbers of rows', 19)
        return 19
    state.svd = 0
    if state.init == 0:
        total_n = state.nrows + n
        if total_n < p:
            destm = gsl_matrix_submatrix(state.R, state.nrows, 0, n, p)
            destv = gsl_vector_subvector(state.QTb, state.nrows, n)
            gsl_matrix_memcpy(destm.matrix, A)
            gsl_vector_memcpy(destv.vector, b)
        else:
            QTb0 = gsl_vector_subvector(state.QTb, 0, p)
            norm_z2 = gsl_vector_ptr(state.QTb, p)
            b1 = _gsl_vector_view()
            R = _gsl_matrix_view()
            tmp_A = None
            tmp_b = None
            if state.nrows > 0:
                srcm = _gsl_matrix_view()
                destm = _gsl_matrix_view()
                srcv = _gsl_vector_view()
                destv = _gsl_vector_view()
                tmp_A = gsl_matrix_alloc(total_n, p)
                tmp_b = gsl_vector_alloc(total_n)
                srcm = gsl_matrix_submatrix(state.R, 0, 0, state.nrows, p)
                destm = gsl_matrix_submatrix(tmp_A, 0, 0, state.nrows, p)
                gsl_matrix_memcpy(destm.matrix, srcm.matrix)
                destm = gsl_matrix_submatrix(tmp_A, state.nrows, 0, n, p)
                gsl_matrix_memcpy(destm.matrix, A)
                srcv = gsl_vector_subvector(state.QTb, 0, state.nrows)
                destv = gsl_vector_subvector(tmp_b, 0, state.nrows)
                gsl_vector_memcpy(destv.vector, srcv.vector)
                destv = gsl_vector_subvector(tmp_b, state.nrows, n)
                gsl_vector_memcpy(destv.vector, b)
                Aptr = tmp_A
                bptr = tmp_b
            else:
                Aptr = A
                bptr = b
            R = gsl_matrix_submatrix(Aptr, 0, 0, p, p)
            b1 = gsl_vector_subvector(bptr, 0, p)
            status = gsl_linalg_QR_decomp_r(Aptr, state.T)
            if status:
                if tmp_A is not None:
                    gsl_matrix_free(tmp_A)
                if tmp_b is not None:
                    gsl_vector_free(tmp_b)
                return status
            gsl_matrix_tricpy(121, 131, state.R, R.matrix)
            for i in range(1, p):
                v = gsl_matrix_subrow(state.R, i, 0, i)
                gsl_vector_set_zero(v.vector)
            gsl_linalg_QR_QTvec_r(Aptr, state.T, bptr, state.work)
            gsl_vector_memcpy(QTb0.vector, b1.vector)
            if total_n > p:
                b2 = gsl_vector_subvector(bptr, p, total_n - p & 18446744073709551615)
                norm_z2[0][norm_z2[1]] = gsl_blas_dnrm2(b2.vector)
            else:
                norm_z2[0][norm_z2[1]] = 0.0
            if tmp_A is not None:
                gsl_matrix_free(tmp_A)
            if tmp_b is not None:
                gsl_vector_free(tmp_b)
            state.init = 1
        state.nrows += n
        return 0
    else:
        QTb0 = gsl_vector_subvector(state.QTb, 0, p)
        norm_z2 = gsl_vector_ptr(state.QTb, p)
        status = gsl_linalg_QR_UR_decomp(state.R, A, state.T)
        if status:
            return status
        gsl_vector_memcpy(state.work, QTb0.vector)
        gsl_blas_dgemv(112, 1.0, A, b, 1.0, state.work)
        gsl_blas_dtrmv(121, 112, 131, state.T, state.work)
        gsl_vector_sub(QTb0.vector, state.work)
        gsl_blas_dgemv(111, -1.0, A, state.work, 1.0, b)
        norm_z2[0][norm_z2[1]] = gsl_hypot(norm_z2[0][norm_z2[1]], gsl_blas_dnrm2(b))
        state.nrows += n
        return 0

def tsqr_solve(lambda_, x, rnorm, snorm, vstate):
    state = _ps(vstate, tsqr_state_t)
    if x.size != state.p:
        gsl_error('solution vector does not match workspace', 19)
        return 19
    elif lambda_ < 0.0:
        gsl_error('regularization parameter should be non-negative', 4)
        return 4
    elif state.init == 0:
        gsl_error('at least p rows must be accumulated before solving', 4)
        return 4
    else:
        QTb0 = gsl_vector_subvector(state.QTb, 0, state.p)
        norm_z2 = state.QTb.data[0][state.QTb.data[1] + state.p * state.QTb.stride]
        if lambda_ == 0.0:
            gsl_vector_memcpy(x, QTb0.vector)
            gsl_blas_dtrsv(121, 111, 131, state.R, x)
            rnorm[0][rnorm[1]] = norm_z2
            snorm[0][snorm[1]] = gsl_blas_dnrm2(x)
        else:
            if state.svd == 0:
                status = tsqr_svd(state)
                if status:
                    return status
            status = gsl_multifit_linear_solve(lambda_, state.R, QTb0.vector, x, rnorm, snorm, state.multifit_workspace_p)
            if status:
                return status
            rnorm[0][rnorm[1]] = gsl_hypot(rnorm[0][rnorm[1]], norm_z2)
        return 0

def tsqr_lcurve(reg_param, rho, eta, vstate):
    state = _ps(vstate, tsqr_state_t)
    QTb0 = gsl_vector_subvector(state.QTb, 0, state.p)
    norm_z2 = state.QTb.data[0][state.QTb.data[1] + state.p * state.QTb.stride]
    if state.init == 0:
        gsl_error('at least p rows must be accumulated before computing L-curve', 4)
        return 4
    if state.svd == 0:
        status = tsqr_svd(state)
        if status:
            return status
    status = gsl_multifit_linear_lcurve(QTb0.vector, reg_param, rho, eta, state.multifit_workspace_p)
    for i in range(rho.size):
        rhoi = gsl_vector_ptr(rho, i)
        rhoi[0][rhoi[1]] = gsl_hypot(rhoi[0][rhoi[1]], norm_z2)
    return status

def tsqr_R(vstate):
    state = _ps(vstate, tsqr_state_t)
    return state.R

def tsqr_QTb(vstate):
    state = _ps(vstate, tsqr_state_t)
    return state.QTb

def tsqr_rcond(rcond, vstate):
    state = _ps(vstate, tsqr_state_t)
    if state.init == 0:
        gsl_error('at least p rows must be accumulated before computing rcond', 4)
        return 4
    return gsl_linalg_tri_rcond(121, state.R, rcond, state.work3)

def tsqr_svd(state):
    status = gsl_multifit_linear_svd(state.R, state.multifit_workspace_p)
    if status:
        gsl_error('error computing SVD of R', status)
        return status
    state.svd = 1
    return 0
tsqr_type = gsl_multilarge_linear_type('tsqr', tsqr_alloc, tsqr_reset, tsqr_accumulate, tsqr_solve, tsqr_rcond, tsqr_lcurve, tsqr_R, tsqr_QTb, tsqr_free)
gsl_multilarge_linear_tsqr = tsqr_type
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dtrmv, gsl_blas_dtrsv
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.rqr import gsl_linalg_QR_QTvec_r, gsl_linalg_QR_decomp_r
from ..linalg.qr_ur import gsl_linalg_QR_UR_decomp
from ..linalg.condest import gsl_linalg_tri_rcond
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_zero
from ..matrix.copy import gsl_matrix_memcpy, gsl_matrix_tricpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.rowcol import gsl_matrix_subrow
from ..multifit.work import gsl_multifit_linear_alloc, gsl_multifit_linear_free
from ..multifit.multireg import gsl_multifit_linear_lcurve, gsl_multifit_linear_solve
from ..multifit.multilinear import gsl_multifit_linear_svd
from ..vector.init import gsl_vector_alloc, gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_ptr
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_sub
from ..vector.subvector import gsl_vector_subvector
