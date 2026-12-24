"""Translated from splinalg/gmres.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_splinalg_itersolve_type

class gmres_state_t(_Struct):
    __slots__ = ('n', 'm', 'r', 'H', 'tau', 'y', 'c', 's', 'normr')

    def __init__(self, n=0, m=0, r=None, H=None, tau=None, y=None, c=None, s=None, normr=0.0):
        self.n = n
        self.m = m
        self.r = r
        self.H = H
        self.tau = tau
        self.y = y
        self.c = c
        self.s = s
        self.normr = normr

    def copy(self):
        return gmres_state_t(self.n, self.m, self.r, self.H, self.tau, self.y, self.c, self.s, self.normr)

def gmres_alloc(n, m):
    if n == 0:
        gsl_error('matrix dimension n must be a positive integer', 4)
        return None
    state = gmres_state_t()
    if not state is not None:
        gsl_error('failed to allocate gmres state', 8)
        return None
    state.n = n
    if m == 0:
        state.m = n if n < 10 else 10
    else:
        state.m = n if n < m else m
    state.r = gsl_vector_alloc(n)
    if not state.r is not None:
        gmres_free(state)
        gsl_error('failed to allocate r vector', 8)
        return None
    state.H = gsl_matrix_alloc(n, state.m + 1)
    if not state.H is not None:
        gmres_free(state)
        gsl_error('failed to allocate H matrix', 8)
        return None
    state.tau = gsl_vector_alloc(state.m + 1)
    if not state.tau is not None:
        gmres_free(state)
        gsl_error('failed to allocate tau vector', 8)
        return None
    state.y = gsl_vector_alloc(state.m + 1)
    if not state.y is not None:
        gmres_free(state)
        gsl_error('failed to allocate y vector', 8)
        return None
    state.c = ([0.0] * state.m, 0)
    state.s = ([0.0] * state.m, 0)
    if not state.c is not None or not state.s is not None:
        gmres_free(state)
        gsl_error('failed to allocate Givens vectors', 8)
        return None
    state.normr = 0.0
    return state

def gmres_free(vstate):
    state = _ps(vstate, gmres_state_t)
    if state.r is not None:
        gsl_vector_free(state.r)
    if state.H is not None:
        gsl_matrix_free(state.H)
    if state.tau is not None:
        gsl_vector_free(state.tau)
    if state.y is not None:
        gsl_vector_free(state.y)

def gmres_iterate(A, b, tol, x, vstate):
    N = A.size1
    state = _ps(vstate, gmres_state_t)
    if N != A.size2:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != b.size:
        gsl_error('matrix does not match right hand side', 19)
        return 19
    elif N != x.size:
        gsl_error('matrix does not match solution vector', 19)
        return 19
    elif N != state.n:
        gsl_error('matrix does not match workspace', 19)
        return 19
    else:
        status = 0
        maxit = state.m
        normb = gsl_blas_dnrm2(b)
        reltol = tol * normb
        H = state.H
        r = state.r
        w = state.y
        Rm = _gsl_matrix_view()
        ym = _gsl_vector_view()
        h0 = gsl_matrix_column(H, 0)
        gsl_matrix_set_zero(H)
        gsl_vector_memcpy(r, b)
        gsl_spblas_dgemv(111, -1.0, A, x, 1.0, r)
        gsl_vector_memcpy(h0.vector, r)
        tau = gsl_linalg_householder_transform(h0.vector)
        gsl_vector_set(state.tau, 0, tau)
        gsl_vector_set_zero(w)
        gsl_vector_set(w, 0, h0.vector.data[0][h0.vector.data[1] + 0 * h0.vector.stride])
        for m in range(1, maxit + 1):
            j = m - 1 & 18446744073709551615
            c = [0.0]
            s = [0.0]
            vm = gsl_matrix_column(H, m)
            vv = gsl_vector_subvector(vm.vector, j, N - j & 18446744073709551615)
            um = gsl_matrix_subcolumn(H, j, j, N - j & 18446744073709551615)
            gsl_vector_set_zero(vm.vector)
            gsl_vector_memcpy(vv.vector, um.vector)
            tau = state.tau.data[0][state.tau.data[1] + j * state.tau.stride]
            gsl_vector_scale(vv.vector, -tau)
            gsl_vector_set(vv.vector, 0, 1.0 - tau)
            for k in range(j - 1, -1, -1):
                uk = gsl_matrix_subcolumn(H, k, k, N - k & 18446744073709551615)
                vk = gsl_vector_subvector(vm.vector, k, N - k & 18446744073709551615)
                tau = state.tau.data[0][state.tau.data[1] + k * state.tau.stride]
                gsl_linalg_householder_hv(tau, uk.vector, vk.vector)
            gsl_spblas_dgemv(111, 1.0, A, vm.vector, 0.0, r)
            gsl_vector_memcpy(vm.vector, r)
            for k in range(j + 1):
                uk = gsl_matrix_subcolumn(H, k, k, N - k & 18446744073709551615)
                vk = gsl_vector_subvector(vm.vector, k, N - k & 18446744073709551615)
                tau = state.tau.data[0][state.tau.data[1] + k * state.tau.stride]
                gsl_linalg_householder_hv(tau, uk.vector, vk.vector)
            if m < N:
                ump1 = gsl_matrix_subcolumn(H, m, m, N - m & 18446744073709551615)
                tau = gsl_linalg_householder_transform(ump1.vector)
                gsl_vector_set(state.tau, j + 1, tau)
            for k in range(j):
                gsl_linalg_givens_gv(vm.vector, k, k + 1, state.c[0][state.c[1] + k], state.s[0][state.s[1] + k])
            if m < N:
                gsl_linalg_givens(vm.vector.data[0][vm.vector.data[1] + j * vm.vector.stride], vm.vector.data[0][vm.vector.data[1] + (j + 1) * vm.vector.stride], (c, 0), (s, 0))
                state.c[0][state.c[1] + j] = c[0]
                state.s[0][state.s[1] + j] = s[0]
                gsl_linalg_givens_gv(vm.vector, j, j + 1, c[0], s[0])
                gsl_linalg_givens_gv(w, j, j + 1, c[0], s[0])
            normr = abs(w.data[0][w.data[1] + (j + 1) * w.stride])
            if normr <= reltol:
                break
        else:
            m = max(1, maxit + 1)
        if m > maxit:
            m = m - 1 & 18446744073709551615
        Rm = gsl_matrix_submatrix(H, 0, 1, m, m)
        ym = gsl_vector_subvector(w, 0, m)
        gsl_blas_dtrsv(121, 111, 131, Rm.matrix, ym.vector)
        gsl_vector_set_zero(r)
        for k in range(m - 1, -1, -1):
            ymk = ym.vector.data[0][ym.vector.data[1] + k * ym.vector.stride]
            uk = gsl_matrix_subcolumn(H, k, k, N - k & 18446744073709551615)
            rk = gsl_vector_subvector(r, k, N - k & 18446744073709551615)
            gsl_vector_set(r, k, r.data[0][r.data[1] + k * r.stride] + ymk)
            tau = state.tau.data[0][state.tau.data[1] + k * state.tau.stride]
            gsl_linalg_householder_hv(tau, uk.vector, rk.vector)
        gsl_vector_add(x, r)
        gsl_vector_memcpy(r, b)
        gsl_spblas_dgemv(111, -1.0, A, x, 1.0, r)
        normr = gsl_blas_dnrm2(r)
        if normr <= reltol:
            status = 0
        else:
            status = -2
        state.normr = normr
        return status

def gmres_normr(vstate):
    state = _ps(vstate, gmres_state_t)
    return state.normr
gmres_type = gsl_splinalg_itersolve_type('gmres', gmres_alloc, gmres_iterate, gmres_normr, gmres_free)
gsl_splinalg_itersolve_gmres = gmres_type
from ..blas.blas import gsl_blas_dnrm2, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.inline import gsl_linalg_givens, gsl_linalg_givens_gv
from ..linalg.householder import gsl_linalg_householder_hv, gsl_linalg_householder_transform
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_zero
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_submatrix
from ..spblas.spdgemv import gsl_spblas_dgemv
from ..vector.oper import gsl_vector_add, gsl_vector_scale
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
