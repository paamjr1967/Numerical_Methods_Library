"""Translated from deriv/deriv.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _Struct, _fdiv, _i32, _idiv, _inf, _nan, _pow
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_deriv_diag, gsl_deriv_parameters

class romb_state_t(_Struct):
    __slots__ = ('expon', 'nexpon', 'QR_data', 'T_data', 'sqrt_cov1', 'g')

    def __init__(self, expon=None, nexpon=0, QR_data=None, T_data=None, sqrt_cov1=0.0, g=None):
        self.expon = [0] * 3 if expon is None else expon
        self.nexpon = nexpon
        self.QR_data = [0.0] * 20 if QR_data is None else QR_data
        self.T_data = [0.0] * 16 if T_data is None else T_data
        self.sqrt_cov1 = sqrt_cov1
        self.g = [0.0] * 5 if g is None else g

    def copy(self):
        return romb_state_t(list(self.expon), self.nexpon, list(self.QR_data), list(self.T_data), self.sqrt_cov1, list(self.g))

def stencil_size(deriv_order, method_order, stencil_type, length):
    if stencil_type == 0:
        radius = (deriv_order + method_order - 1 & 4294967295) // 2
        length[0][length[1]] = 2 * radius + 1 & 18446744073709551615
    elif stencil_type == 1 or stencil_type == 2:
        length[0][length[1]] = deriv_order + method_order & 18446744073709551615
    else:
        gsl_error('invalid stencil_type', 1)
        return 1
    return 0

def stencil_fill(stencil_type, n, stencil):
    stencil_b, stencil_o = stencil or _N
    if n == 0:
        gsl_error('stencil length must be > 0', 19)
        return 19
    else:
        if stencil_type == 0:
            mid = _idiv(n, 2)
            if not n & 1:
                gsl_error('central stencils require odd length', 1)
                return 1
            for i in range(1, mid + 1):
                stencil_b[stencil_o + (mid - i)] = -float(i)
                stencil_b[stencil_o + (mid + i)] = float(i)
            stencil_b[stencil_o + mid] = 0.0
        elif stencil_type == 1:
            for i in range(n):
                stencil_b[stencil_o + i] = float(i)
        elif stencil_type == 2:
            for i in range(n - 1, 0, -1):
                stencil_b[stencil_o + (n - i - 1)] = float(-i)
            stencil_b[stencil_o + (n - 1)] = 0.0
        else:
            gsl_error('invalid stencil_type', 1)
            return 1
        return 0

def fornberg_weights(nodes, n, max_deriv, x0, weights):
    nodes_b, nodes_o = nodes or _N
    weights_b, weights_o = weights or _N
    if n < max_deriv + 1 & 4294967295:
        gsl_error('length of nodes[] insufficient', 19)
        return 19
    else:
        c1 = 1.0
        c4 = nodes_b[nodes_o] - x0
        weights_b[weights_o] = 1.0
        for i in range(1, n * (max_deriv + 1) & 4294967295):
            weights_b[weights_o + i] = 0.0
        for i in range(1, n):
            mn = _i32(i if i < max_deriv else max_deriv) & 4294967295
            c2 = 1.0
            c5 = c4
            c4 = nodes_b[nodes_o + i] - x0
            for j in range(i):
                c3 = nodes_b[nodes_o + i] - nodes_b[nodes_o + j]
                c3_r = 1.0 / c3 if c3 else _fdiv(1.0, c3)
                c2 = c2 * c3
                if j == i - 1 & 4294967295:
                    c2_r = 1.0 / c2 if c2 else _fdiv(1.0, c2)
                    k = mn
                    while k >= 1:
                        tmp1 = weights_b[weights_o + (i - 1 + (k - 1) * n)]
                        tmp2 = weights_b[weights_o + (i - 1 + k * n)]
                        weights_b[weights_o + (i + k * n)] = c1 * (k * tmp1 - c5 * tmp2) * c2_r
                        k = k - 1 & 4294967295
                    weights_b[weights_o + i] = -c1 * c5 * weights_b[weights_o + (i - 1)] * c2_r
                k = mn
                while k >= 1:
                    tmp1 = weights_b[weights_o + (j + k * n)]
                    tmp2 = weights_b[weights_o + (j + (k - 1) * n)]
                    weights_b[weights_o + (j + k * n)] = (c4 * tmp1 - k * tmp2) * c3_r
                    k = k - 1 & 4294967295
                weights_b[weights_o + j] = c4 * weights_b[weights_o + j] * c3_r
            c1 = c2
        return 0

def geometric_fill(max_val, ratio, n, result):
    result_b, result_o = result or _N
    factor = 1.0
    for i in range(n):
        result_b[result_o + i] = max_val * factor
        factor = factor / ratio if ratio else _fdiv(factor, ratio)
    return 0

def deriv_init(params, nstencil, stencil, weights, W):
    A = _gsl_matrix_view()
    if params.flags != 0:
        gsl_error('flags are reserved and must be 0', 4)
        return 4
    status = stencil_size(params.deriv_order, params.method_order, params.stencil_type, nstencil)
    if status:
        return status
    if nstencil[0][nstencil[1]] > 20:
        gsl_error('stencil_size exceeds GSL_DERIV_MAX_STENCIL', 19)
        return 19
    stencil_fill(params.stencil_type, nstencil[0][nstencil[1]], stencil)
    status = fornberg_weights(stencil, nstencil[0][nstencil[1]], params.deriv_order, 0.0, weights)
    if status:
        return status
    A = gsl_matrix_view_array(weights, params.deriv_order + 1 & 18446744073709551615, nstencil[0][nstencil[1]])
    W._set(gsl_matrix_row(A.matrix, params.deriv_order))
    return 0

def vec2mat(v, A):
    M = A.size1
    N = A.size2
    for i in range(M):
        for j in range(N):
            gsl_matrix_set(A, i, j, v.data[0][v.data[1] + (i + j) * v.stride])
    return 0

def romb_init(params, step_ratio, state):
    nexpon = params.romberg_terms
    if nexpon > 3:
        gsl_error('nexpon must be <= ROMBERG_MAX_TERMS', 1)
        return 1
    else:
        M = nexpon + 2
        N = nexpon + 1
        srinv = 1.0 / step_ratio if step_ratio else _fdiv(1.0, step_ratio)
        A = gsl_matrix_view_array((state.QR_data, 0), M, N)
        T = gsl_matrix_view_array((state.T_data, 0), N, N)
        R = gsl_matrix_const_submatrix(A.matrix, 0, 0, N, N)
        y_data = [0.0] * 4
        y = gsl_vector_view_array((y_data, 0), N)
        state.nexpon = nexpon
        if params.stencil_type == 0:
            for j in range(nexpon):
                state.expon[j] = 2 * (j + 1) + params.method_order - 2 & 4294967295
        else:
            for j in range(nexpon):
                state.expon[j] = j + 1 + params.method_order - 1 & 4294967295
        for i in range(M):
            gsl_matrix_set(A.matrix, i, 0, 1.0)
        for j in range(1, N):
            base = gsl_pow_uint(srinv, state.expon[j - 1])
            value = 1.0
            for i in range(M):
                gsl_matrix_set(A.matrix, i, j, value)
                value *= base
        gsl_linalg_QR_decomp_r(A.matrix, T.matrix)
        gsl_vector_set_zero(y.vector)
        y_data[0] = 1.0
        gsl_blas_dtrsv(121, 112, 131, R.matrix, y.vector)
        state.sqrt_cov1 = gsl_blas_dnrm2(y.vector)
        b_data = [0.0] * 5
        x_data = [0.0] * 5
        work_data = [0.0] * 4
        b = gsl_vector_view_array((b_data, 0), M)
        x = gsl_vector_view_array((x_data, 0), M)
        work = gsl_vector_view_array((work_data, 0), N)
        for i in range(M):
            gsl_vector_set_basis(b.vector, i)
            gsl_linalg_QR_lssolve_r(A.matrix, T.matrix, b.vector, x.vector, work.vector)
            state.g[i] = x_data[0]
        return 0

def romb_extrap(der_init, err_init, der_romb, errest, state):
    nexpon = state.nexpon
    M = nexpon + 2
    N = nexpon + 1
    nderiv = der_init.size
    nromb = nderiv - N & 18446744073709551615
    if nexpon > 3:
        gsl_error('nexpon must be <= ROMBERG_MAX_TERMS', 1)
        return 1
    elif der_romb.size != nromb:
        gsl_error('der_romb has wrong size', 19)
        return 19
    elif errest.size != nromb:
        gsl_error('errest has wrong size', 19)
        return 19
    else:
        t95 = 12.7062047361747
        rhs_data = [0.0] * 500
        coef_data = [0.0] * 500
        work_data = [0.0] * 400
        s_data = [0.0] * 100
        QR = gsl_matrix_const_view_array((state.QR_data, 0), M, N)
        T = gsl_matrix_const_view_array((state.T_data, 0), N, N)
        work = gsl_matrix_view_array((work_data, 0), N, nromb)
        rhs = gsl_matrix_view_array((rhs_data, 0), M, nromb)
        coef = gsl_matrix_view_array((coef_data, 0), M, nromb)
        s = gsl_vector_view_array((s_data, 0), nromb)
        v = _gsl_vector_view()
        vec2mat(der_init, rhs.matrix)
        gsl_linalg_QR_lssolvem_r(QR.matrix, T.matrix, rhs.matrix, coef.matrix, work.matrix)
        v = gsl_matrix_row(coef.matrix, 0)
        gsl_vector_memcpy(der_romb, v.vector)
        for j in range(nromb):
            cj = gsl_matrix_const_subcolumn(coef.matrix, j, N, M - N & 18446744073709551615)
            s_data[j] = gsl_blas_dnrm2(cj.vector)
        gsl_vector_axpby(t95 * state.sqrt_cov1, s.vector, 0.0, errest)
        for j in range(nromb):
            e = errest.data[0][errest.data[1] + j * errest.stride]
            dj = der_romb.data[0][der_romb.data[1] + j * der_romb.stride]
            if err_init is not None:
                eround = 0.0
                for k in range(M):
                    eround += abs(state.g[k]) * err_init.data[0][err_init.data[1] + (j + k) * err_init.stride]
                e = e if e > eround else eround
            if nromb > 1:
                dmin = _inf
                if j > 0:
                    dmin = dmin if dmin < abs(dj - der_romb.data[0][der_romb.data[1] + (j - 1 & 18446744073709551615) * der_romb.stride]) else abs(dj - der_romb.data[0][der_romb.data[1] + (j - 1 & 18446744073709551615) * der_romb.stride])
                if j + 1 < nromb:
                    dmin = dmin if dmin < abs(dj - der_romb.data[0][der_romb.data[1] + (j + 1) * der_romb.stride]) else abs(dj - der_romb.data[0][der_romb.data[1] + (j + 1) * der_romb.stride])
                e = e if e > dmin else dmin
            gsl_vector_set(errest, j, e)
        return 0

def scale_get(params, x, idx, scale):
    if params.step_policy == 1:
        scale[0][scale[1]] = abs(x) if abs(x) > 1.0 else 1.0
    elif params.step_policy == 2:
        if params.scales is None:
            gsl_error('user-supplied scales vector is NULL', 1)
            return 1
        if idx >= params.scales.size:
            gsl_error('idx does not exist in user-supplied scales vector', 19)
            return 19
        scale[0][scale[1]] = params.scales.data[0][params.scales.data[1] + idx * params.scales.stride]
    else:
        scale[0][scale[1]] = 1.0
    return 0

def filter_get(params, filter):
    if params.filter == 0:
        filter[0][filter[1]] = gsl_deriv_cand_filter_none
        return 0
    else:
        gsl_error('unknown candidate filter', 4)
        return 4

def adaptive_check(params):
    if params.deriv_order > 10:
        gsl_error('derivative order exceeds GSL_DERIV_MAX_DERIV_ORDER', 1)
        return 1
    elif params.method_order < 1 or params.method_order > 10:
        gsl_error('method order must be in [1,GSL_DERIV_MAX_METHOD_ORDER]', 1)
        return 1
    elif params.romberg_terms > 3:
        gsl_error('romberg terms must be <= ROMBERG_MAX_TERMS', 1)
        return 1
    elif params.max_step <= 0.0:
        gsl_error('max_step must be > 0', 1)
        return 1
    elif params.min_step <= 0.0:
        gsl_error('min_step must be > 0', 1)
        return 1
    elif params.min_step >= params.max_step:
        gsl_error('min_step must be < max_step', 1)
        return 1
    elif params.nstep < params.romberg_terms + 2 & 18446744073709551615:
        gsl_error('nstep must be >= romberg_terms + 2', 1)
        return 1
    elif params.nstep > 100:
        gsl_error('nstep exceeds GSL_DERIV_MAX_STEPS', 1)
        return 1
    return 0

def gsl_deriv_default_parameters(deriv_order, method_order):
    h0 = _pow(2.220446049250313e-16, _fdiv(1.0, float(deriv_order + method_order & 4294967295)))
    params = gsl_deriv_parameters()
    params.deriv_order = deriv_order
    params.method_order = method_order
    params.stencil_type = 0
    params.romberg_terms = 2
    params.filter = 0
    params.step_policy = 0
    params.min_step = 0.01 * h0
    params.max_step = 1000.0 * h0
    params.nstep = 25
    params.scales = None
    params.flags = 0
    return params

def gsl_deriv_fixed(params, f, x, h, result, esterr, neval):
    x = [x]
    xv = gsl_vector_const_view_array((x, 0), 1)
    rv = gsl_vector_view_array(result, 1)
    ev = gsl_vector_view_array(esterr, 1)
    return gsl_deriv_fixed_v(params, f, xv.vector, h, rv.vector, ev.vector, neval)

def gsl_deriv_fixed_v(params, f, x, h, result, esterr, neval):
    n = x.size
    if params.deriv_order > 10:
        gsl_error('derivative order exceeds GSL_DERIV_MAX_DERIV_ORDER', 1)
        return 1
    elif params.method_order < 1 or params.method_order > 10:
        gsl_error('method order must be in [1,GSL_DERIV_MAX_METHOD_ORDER]', 1)
        return 1
    elif h <= 0.0:
        gsl_error('h must be > 0', 1)
        return 1
    elif result.size != n:
        gsl_error('result must have same length as x', 19)
        return 19
    elif esterr.size != n:
        gsl_error('esterr must have same length as x', 19)
        return 19
    else:
        ratio = 2.0
        stencil = [0.0] * 20
        unit_weights_all = [0.0] * 220
        unit_weights = _gsl_vector_view()
        stencil_size_1 = [0]
        neval[0][neval[1]] = 0
        status = deriv_init(params, (stencil_size_1, 0), (stencil, 0), (unit_weights_all, 0), unit_weights)
        if status:
            return status
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            D1 = [0.0]
            D2 = [0.0]
            round1 = [0.0]
            status = fd_apply(f, xi, h, unit_weights.vector, (stencil, 0), stencil_size_1[0], params.deriv_order, (D1, 0), (round1, 0), neval)
            if status:
                return status
            status = fd_apply(f, xi, h / ratio if ratio else _fdiv(h, ratio), unit_weights.vector, (stencil, 0), stencil_size_1[0], params.deriv_order, (D2, 0), None, neval)
            if status:
                return status
            gsl_vector_set(result, i, D1[0])
            gsl_vector_set(esterr, i, abs(D1[0] - D2[0]) + round1[0])
        return 0

def gsl_deriv_adaptive(params, f, x, result, esterr, final_step, neval, diag):
    x = [x]
    xv = gsl_vector_const_view_array((x, 0), 1)
    rv = gsl_vector_view_array(result, 1)
    ev = gsl_vector_view_array(esterr, 1)
    fv = gsl_vector_view_array(final_step, 1)
    return gsl_deriv_adaptive_v(params, f, xv.vector, rv.vector, ev.vector, fv.vector, neval, diag)

def gsl_deriv_adaptive_v(params, f, x, result, esterr, final_step, neval, diag):
    n = x.size
    status = adaptive_check(params)
    if status:
        return status
    elif params.step_policy == 2 and (params.scales is None or params.scales.size != n):
        gsl_error('user-supplied scales vector has wrong size', 19)
        return 19
    elif result.size != n:
        gsl_error('result must have same length as x', 19)
        return 19
    elif esterr.size != n:
        gsl_error('esterr must have same length as x', 19)
        return 19
    elif final_step.size != n:
        gsl_error('final_step must have same length as x', 19)
        return 19
    else:
        cfilter = [None]
        cselect = gsl_deriv_cand_select_minerr
        diag_local = gsl_deriv_diag()
        dptr = diag_local if diag is None else diag
        unit_weights = _gsl_vector_view()
        romb_state = romb_state_t()
        neval[0][neval[1]] = 0
        gsl_vector_set_all(result, _nan)
        gsl_vector_set_all(esterr, _nan)
        gsl_vector_set_all(final_step, _nan)
        dptr.params._set(params)
        status = filter_get(params, (cfilter, 0))
        if status:
            return status
        status = deriv_init(params, (_Field(dptr, 'stencil_size'), 0), (dptr.stencil, 0), (dptr.fornberg_weights, 0), unit_weights)
        if status:
            return status
        dptr.step_ratio = _pow(params.max_step / params.min_step if params.min_step else _fdiv(params.max_step, params.min_step), _fdiv(1.0, params.nstep - 1.0))
        dptr.nstep = params.nstep
        status = geometric_fill(params.max_step, dptr.step_ratio, dptr.nstep, (dptr.h, 0))
        if status:
            return status
        dptr.nromb = dptr.nstep - params.romberg_terms - 1 & 18446744073709551615
        romb_init(params, dptr.step_ratio, romb_state)
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            der_init = gsl_vector_view_array((dptr.der_init, 0), dptr.nstep)
            err_init = gsl_vector_view_array((dptr.err_init, 0), dptr.nstep)
            der_romb = gsl_vector_view_array((dptr.der_romb, 0), dptr.nromb)
            err_romb = gsl_vector_view_array((dptr.err_romb, 0), dptr.nromb)
            step_romb = gsl_vector_view_array((dptr.h, 0), dptr.nromb)
            scale_i = [0.0]
            isel = [0]
            dptr.flags = 0
            status = scale_get(params, xi, i, (scale_i, 0))
            if status:
                return status
            dptr.x = xi
            j = 0
            while j < dptr.nstep:
                h_ij = scale_i[0] * dptr.h[j]
                status = fd_apply(f, xi, h_ij, unit_weights.vector, (dptr.stencil, 0), dptr.stencil_size, params.deriv_order, (dptr.der_init, j), (dptr.err_init, j), neval)
                if status:
                    return status
                j += 1
            romb_extrap(der_init.vector, err_init.vector, der_romb.vector, err_romb.vector, romb_state)
            status = cfilter[0].filter(der_romb.vector, err_romb.vector, dptr.cand)
            if status:
                return status
            status = cselect.select(dptr.cand, der_romb.vector, err_romb.vector, step_romb.vector, (_Field(dptr, 'der_select'), 0), (_Field(dptr, 'err_select'), 0), (_Field(dptr, 'step_select'), 0), (isel, 0))
            if status:
                return status
            if isel[0] == 0:
                dptr.flags = dptr.flags | 1
            if isel[0] == dptr.nromb - 1 & 18446744073709551615:
                dptr.flags = dptr.flags | 2
            gsl_vector_set(result, i, dptr.der_select)
            gsl_vector_set(esterr, i, dptr.err_select)
            gsl_vector_set(final_step, i, dptr.step_select)
        return 0

def fd_apply(f, x0, h, weights, stencil, stencil_size, deriv_order, result, abserr_round, neval):
    stencil_b, stencil_o = stencil or _N
    if weights.size != stencil_size:
        gsl_error('weights does not match stencil_size', 19)
        return 19
    else:
        fac = gsl_pow_uint(1.0 / h if h else _fdiv(1.0, h), deriv_order)
        sum = 0.0
        sumabs = 0.0
        c = 0.0
        for k in range(stencil_size):
            wk = weights.data[0][weights.data[1] + k * weights.stride]
            x_eval = x0 + h * stencil_b[stencil_o + k]
            fk = f.function(x_eval, f.params)
            term = wk * fk
            y = term - c
            t = sum + y
            c = t - sum - y
            sum = t
            sumabs += abs(term)
        result[0][result[1]] = sum * fac
        neval[0][neval[1]] = neval[0][neval[1]] + stencil_size
        if abserr_round is not None:
            abserr_round[0][abserr_round[1]] = 2.220446049250313e-16 * sumabs * fac
        return 0
from ..blas.blas import gsl_blas_dnrm2, gsl_blas_dtrsv
from ..deriv.cand import gsl_deriv_cand_filter_none, gsl_deriv_cand_select_minerr
from .._err import gsl_error
from ..linalg.rqr import gsl_linalg_QR_decomp_r, gsl_linalg_QR_lssolve_r, gsl_linalg_QR_lssolvem_r
from ..matrix.rowcol import gsl_matrix_const_subcolumn, gsl_matrix_row
from ..matrix.submatrix import gsl_matrix_const_submatrix
from ..matrix.view import gsl_matrix_const_view_array, gsl_matrix_view_array
from ..matrix.matrix import gsl_matrix_set
from ..sys.pow_int import gsl_pow_uint
from ..vector.oper import gsl_vector_axpby
from ..vector.view import gsl_vector_const_view_array, gsl_vector_view_array
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all, gsl_vector_set_basis, gsl_vector_set_zero
