"""Translated from eigen/francis.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _ainc, _fdiv, _floor, _int, _sqrt
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_eigen_francis_workspace

def gsl_eigen_francis_alloc():
    w = gsl_eigen_francis_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = 0
    w.max_iterations = 0
    w.n_iter = 0
    w.n_evals = 0
    w.compute_t = 0
    w.Z = None
    w.H = None
    return w

def gsl_eigen_francis_free(w):
    if not w is not None:
        return

def gsl_eigen_francis_T(compute_t, w):
    w.compute_t = compute_t

def gsl_eigen_francis(H, eval, w):
    if H.size1 != H.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif eval.size != H.size1:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    else:
        N = H.size1
        w.size = N
        w.max_iterations = 30 * N
        w.H = H
        w.n_iter = 0
        w.n_evals = 0
        for j in range(N - 3):
            gsl_matrix_set(H, (j & 18446744073709551615) + 2, j & 18446744073709551615, 0.0)
            gsl_matrix_set(H, (j & 18446744073709551615) + 3, j & 18446744073709551615, 0.0)
        if N > 2:
            gsl_matrix_set(H, N - 1 & 18446744073709551615, N - 3 & 18446744073709551615, 0.0)
        francis_schur_decomp(H, eval, w)
        if w.n_evals != N:
            gsl_error('maximum iterations reached without finding all eigenvalues', 11)
            return 11
        return 0

def gsl_eigen_francis_Z(H, eval, Z, w):
    w.Z = Z
    s = gsl_eigen_francis(H, eval, w)
    w.Z = None
    return s

def francis_schur_decomp(H, eval, w):
    m = _gsl_matrix_view()
    lambda1 = [0.0, 0.0]
    lambda2 = [0.0, 0.0]
    N = H.size1
    m = gsl_matrix_submatrix(H, 0, 0, N, N)
    while N > 2 and _ainc(w, 'n_iter', 1, 1) < w.max_iterations:
        q = francis_search_subdiag_small_elements(m.matrix)
        if q == 0:
            francis_qrstep(m.matrix, w)
            continue
        if q == N - 1 & 18446744073709551615:
            lambda1[0] = m.matrix.data[0][m.matrix.data[1] + q * m.matrix.tda + q]
            lambda1[1] = 0.0
            gsl_vector_complex_set(eval, w.n_evals, lambda1)
            w.n_evals = w.n_evals + 1
            w.n_iter = 0
            N = N - 1 & 18446744073709551615
            m = gsl_matrix_submatrix(m.matrix, 0, 0, N, N)
        elif q == N - 2 & 18446744073709551615:
            v = _gsl_matrix_view()
            v = gsl_matrix_submatrix(m.matrix, q, q, 2, 2)
            francis_schur_standardize(v.matrix, (lambda1, 0), (lambda2, 0), w)
            gsl_vector_complex_set(eval, w.n_evals, lambda1)
            gsl_vector_complex_set(eval, w.n_evals + 1, lambda2)
            w.n_evals = w.n_evals + 2
            w.n_iter = 0
            N = N - 2 & 18446744073709551615
            m = gsl_matrix_submatrix(m.matrix, 0, 0, N, N)
        elif q == 1:
            lambda1[0] = m.matrix.data[0][m.matrix.data[1] + 0 * m.matrix.tda + 0]
            lambda1[1] = 0.0
            gsl_vector_complex_set(eval, w.n_evals, lambda1)
            w.n_evals = w.n_evals + 1
            w.n_iter = 0
            N = N - 1 & 18446744073709551615
            m = gsl_matrix_submatrix(m.matrix, 1, 1, N, N)
        elif q == 2:
            v = _gsl_matrix_view()
            v = gsl_matrix_submatrix(m.matrix, 0, 0, 2, 2)
            francis_schur_standardize(v.matrix, (lambda1, 0), (lambda2, 0), w)
            gsl_vector_complex_set(eval, w.n_evals, lambda1)
            gsl_vector_complex_set(eval, w.n_evals + 1, lambda2)
            w.n_evals = w.n_evals + 2
            w.n_iter = 0
            N = N - 2 & 18446744073709551615
            m = gsl_matrix_submatrix(m.matrix, 2, 2, N, N)
        else:
            v = _gsl_matrix_view()
            v = gsl_matrix_submatrix(m.matrix, q, q, N - q & 18446744073709551615, N - q & 18446744073709551615)
            francis_schur_decomp(v.matrix, eval, w)
            v = gsl_matrix_submatrix(m.matrix, 0, 0, q, q)
            francis_schur_decomp(v.matrix, eval, w)
            N = 0
    if N == 1:
        lambda1[0] = m.matrix.data[0][m.matrix.data[1] + 0 * m.matrix.tda + 0]
        lambda1[1] = 0.0
        gsl_vector_complex_set(eval, w.n_evals, lambda1)
        w.n_evals = w.n_evals + 1
        w.n_iter = 0
    elif N == 2:
        francis_schur_standardize(m.matrix, (lambda1, 0), (lambda2, 0), w)
        gsl_vector_complex_set(eval, w.n_evals, lambda1)
        gsl_vector_complex_set(eval, w.n_evals + 1, lambda2)
        w.n_evals = w.n_evals + 2
        w.n_iter = 0

def francis_qrstep(H, w):
    N = H.size1
    m = _gsl_matrix_view()
    dat = [0.0] * 3
    v2 = _gsl_vector_view()
    v3 = _gsl_vector_view()
    top = 0
    v2 = gsl_vector_view_array((dat, 0), 2)
    v3 = gsl_vector_view_array((dat, 0), 3)
    if w.n_iter % 10 == 0:
        s = abs(H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)]) + abs(H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 3 & 18446744073709551615)])
        h_nn = H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)] + 0.75 * s
        h_nm1nm1 = h_nn
        h_cross = -0.4375 * s * s
    else:
        h_nn = H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)]
        h_nm1nm1 = H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)]
        h_cross = H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)] * H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)]
        disc = 0.5 * (h_nm1nm1 - h_nn)
        disc = disc * disc + h_cross
        if disc > 0.0:
            disc = _sqrt(disc)
            ave = 0.5 * (h_nm1nm1 + h_nn)
            if abs(h_nm1nm1) - abs(h_nn) > 0.0:
                h_nm1nm1 = h_nm1nm1 * h_nn - h_cross
                h_nn = _fdiv(h_nm1nm1, disc * (1 if ave >= 0.0 else -1) + ave)
            else:
                h_nn = disc * (1 if ave >= 0.0 else -1) + ave
            h_nm1nm1 = h_nn
            h_cross = 0.0
    h_tmp1 = h_nm1nm1 - H.data[0][H.data[1] + 0 * H.tda + 0]
    h_tmp2 = h_nn - H.data[0][H.data[1] + 0 * H.tda + 0]
    dat[0] = _fdiv(h_tmp1 * h_tmp2 - h_cross, H.data[0][H.data[1] + 1 * H.tda + 0]) + H.data[0][H.data[1] + 0 * H.tda + 1]
    dat[1] = H.data[0][H.data[1] + 1 * H.tda + 1] - H.data[0][H.data[1] + 0 * H.tda + 0] - h_tmp1 - h_tmp2
    dat[2] = H.data[0][H.data[1] + 2 * H.tda + 1]
    scale = abs(dat[0]) + abs(dat[1]) + abs(dat[2])
    if scale != 0.0:
        dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
        dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
        dat[2] = dat[2] / scale if scale else _fdiv(dat[2], scale)
    if w.Z is not None or w.compute_t:
        top = francis_get_submatrix(w.H, H)
    for i in range(N - 2 & 18446744073709551615):
        tau_i = gsl_linalg_householder_transform(v3.vector)
        if tau_i != 0.0:
            q = 0 if 1 > i - 1 else i - 1 & 18446744073709551615
            r = i + 3 if i + 3 < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615
            if w.compute_t:
                m = gsl_matrix_submatrix(w.H, top + i, top + q, 3, w.size - top - q & 18446744073709551615)
                gsl_linalg_householder_hm(tau_i, v3.vector, m.matrix)
                m = gsl_matrix_submatrix(w.H, 0, top + i, top + r + 1, 3)
                gsl_linalg_householder_mh(tau_i, v3.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(H, i, q, 3, N - q & 18446744073709551615)
                gsl_linalg_householder_hm(tau_i, v3.vector, m.matrix)
                m = gsl_matrix_submatrix(H, 0, i, r + 1, 3)
                gsl_linalg_householder_mh(tau_i, v3.vector, m.matrix)
            if w.Z is not None:
                m = gsl_matrix_submatrix(w.Z, 0, top + i, w.size, 3)
                gsl_linalg_householder_mh(tau_i, v3.vector, m.matrix)
        dat[0] = H.data[0][H.data[1] + (i + 1) * H.tda + i]
        dat[1] = H.data[0][H.data[1] + (i + 2) * H.tda + i]
        if i < N - 3 & 18446744073709551615:
            dat[2] = H.data[0][H.data[1] + (i + 3) * H.tda + i]
        scale = abs(dat[0]) + abs(dat[1]) + abs(dat[2])
        if scale != 0.0:
            dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
            dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
            dat[2] = dat[2] / scale if scale else _fdiv(dat[2], scale)
    scale = abs(dat[0]) + abs(dat[1])
    if scale != 0.0:
        dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
        dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
    tau_i = gsl_linalg_householder_transform(v2.vector)
    if w.compute_t:
        m = gsl_matrix_submatrix(w.H, top + N - 2 & 18446744073709551615, top + N - 3 & 18446744073709551615, 2, w.size - top - N + 3 & 18446744073709551615)
        gsl_linalg_householder_hm(tau_i, v2.vector, m.matrix)
        m = gsl_matrix_submatrix(w.H, 0, top + N - 2 & 18446744073709551615, top + N, 2)
        gsl_linalg_householder_mh(tau_i, v2.vector, m.matrix)
    else:
        m = gsl_matrix_submatrix(H, N - 2 & 18446744073709551615, N - 3 & 18446744073709551615, 2, 3)
        gsl_linalg_householder_hm(tau_i, v2.vector, m.matrix)
        m = gsl_matrix_submatrix(H, 0, N - 2 & 18446744073709551615, N, 2)
        gsl_linalg_householder_mh(tau_i, v2.vector, m.matrix)
    if w.Z is not None:
        m = gsl_matrix_submatrix(w.Z, 0, top + N - 2 & 18446744073709551615, w.size, 2)
        gsl_linalg_householder_mh(tau_i, v2.vector, m.matrix)
    return 0

def francis_search_subdiag_small_elements(A):
    N = A.size1
    for i in range(N - 1 & 18446744073709551615, 0, -1):
        sel = A.data[0][A.data[1] + i * A.tda + (i - 1 & 18446744073709551615)]
        del_ = A.data[0][A.data[1] + i * A.tda + i]
        dpel = A.data[0][A.data[1] + (i - 1 & 18446744073709551615) * A.tda + (i - 1 & 18446744073709551615)]
        if sel == 0.0 or abs(sel) < 2.220446049250313e-16 * (abs(del_) + abs(dpel)):
            gsl_matrix_set(A, i, i - 1 & 18446744073709551615, 0.0)
            return i
    return 0

def francis_schur_standardize(A, eval1, eval2, w):
    N = w.size
    cs = [0.0]
    sn = [0.0]
    top = francis_get_submatrix(w.H, A)
    francis_standard_form(A, (cs, 0), (sn, 0))
    eval1[0][eval1[1]] = A.data[0][A.data[1] + 0 * A.tda + 0]
    eval2[0][eval2[1]] = A.data[0][A.data[1] + 1 * A.tda + 1]
    if A.data[0][A.data[1] + 1 * A.tda + 0] == 0.0:
        eval1[0][eval1[1] + 1] = 0.0
        eval2[0][eval2[1] + 1] = 0.0
    else:
        tmp = _sqrt(abs(A.data[0][A.data[1] + 0 * A.tda + 1]) * abs(A.data[0][A.data[1] + 1 * A.tda + 0]))
        eval1[0][eval1[1] + 1] = tmp
        eval2[0][eval2[1] + 1] = -tmp
    if w.compute_t:
        xv = _gsl_vector_view()
        yv = _gsl_vector_view()
        if top < N - 2 & 18446744073709551615:
            xv = gsl_matrix_subrow(w.H, top, top + 2, N - top - 2 & 18446744073709551615)
            yv = gsl_matrix_subrow(w.H, top + 1, top + 2, N - top - 2 & 18446744073709551615)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if top > 0:
            xv = gsl_matrix_subcolumn(w.H, top, 0, top)
            yv = gsl_matrix_subcolumn(w.H, top + 1, 0, top)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    if w.Z is not None:
        xv = _gsl_vector_view()
        yv = _gsl_vector_view()
        xv = gsl_matrix_column(w.Z, top)
        yv = gsl_matrix_column(w.Z, top + 1)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])

def francis_get_submatrix(A, B):
    diff = B.data[1] - A.data[1] & 18446744073709551615
    ratio = _fdiv(float(diff), float(A.tda + 1))
    top = _int(_floor(ratio))
    return top

def francis_standard_form(A, cs, sn):
    a = A.data[0][A.data[1] + 0 * A.tda + 0]
    b = A.data[0][A.data[1] + 0 * A.tda + 1]
    c = A.data[0][A.data[1] + 1 * A.tda + 0]
    d = A.data[0][A.data[1] + 1 * A.tda + 1]
    if c == 0.0:
        cs[0][cs[1]] = 1.0
        sn[0][sn[1]] = 0.0
    elif b == 0.0:
        cs[0][cs[1]] = 0.0
        sn[0][sn[1]] = 1.0
        tmp = d
        d = a
        a = tmp
        b = -c
        c = 0.0
    elif a - d == 0.0 and (1 if b >= 0.0 else -1) != (1 if c >= 0.0 else -1):
        cs[0][cs[1]] = 1.0
        sn[0][sn[1]] = 0.0
    else:
        tmp = a - d
        p = 0.5 * tmp
        bcmax = abs(b) if abs(b) > abs(c) else abs(c)
        bcmis = (abs(b) if abs(b) < abs(c) else abs(c)) * (1 if b >= 0.0 else -1) * (1 if c >= 0.0 else -1)
        scale = abs(p) if abs(p) > bcmax else bcmax
        z = (p / scale if scale else _fdiv(p, scale)) * p + (bcmax / scale if scale else _fdiv(bcmax, scale)) * bcmis
        if z >= 8.881784197001252e-16:
            z = p + (1 if p >= 0.0 else -1) * abs(_sqrt(scale) * _sqrt(z))
            a = d + z
            d -= (bcmax / z if z else _fdiv(bcmax, z)) * bcmis
            tau = gsl_hypot(c, z)
            cs[0][cs[1]] = z / tau if tau else _fdiv(z, tau)
            sn[0][sn[1]] = c / tau if tau else _fdiv(c, tau)
            b -= c
            c = 0.0
        else:
            sigma = b + c
            tau = gsl_hypot(sigma, tmp)
            cs[0][cs[1]] = _sqrt(0.5 * (1.0 + (abs(sigma) / tau if tau else _fdiv(abs(sigma), tau))))
            sn[0][sn[1]] = -_fdiv(p, tau * cs[0][cs[1]]) * (1 if sigma >= 0.0 else -1)
            aa = a * cs[0][cs[1]] + b * sn[0][sn[1]]
            bb = -a * sn[0][sn[1]] + b * cs[0][cs[1]]
            cc = c * cs[0][cs[1]] + d * sn[0][sn[1]]
            dd = -c * sn[0][sn[1]] + d * cs[0][cs[1]]
            a = aa * cs[0][cs[1]] + cc * sn[0][sn[1]]
            b = bb * cs[0][cs[1]] + dd * sn[0][sn[1]]
            c = -aa * sn[0][sn[1]] + cc * cs[0][cs[1]]
            d = -bb * sn[0][sn[1]] + dd * cs[0][cs[1]]
            tmp = 0.5 * (a + d)
            d = tmp
            a = d
            if c != 0.0:
                if b != 0.0:
                    if (1 if b >= 0.0 else -1) == (1 if c >= 0.0 else -1):
                        sab = _sqrt(abs(b))
                        sac = _sqrt(abs(c))
                        p = (1 if c >= 0.0 else -1) * abs(sab * sac)
                        tau = _fdiv(1.0, _sqrt(abs(b + c)))
                        a = tmp + p
                        d = tmp - p
                        b -= c
                        c = 0.0
                        cs1 = sab * tau
                        sn1 = sac * tau
                        tmp = cs[0][cs[1]] * cs1 - sn[0][sn[1]] * sn1
                        sn[0][sn[1]] = cs[0][cs[1]] * sn1 + sn[0][sn[1]] * cs1
                        cs[0][cs[1]] = tmp
                else:
                    b = -c
                    c = 0.0
                    tmp = cs[0][cs[1]]
                    cs[0][cs[1]] = -sn[0][sn[1]]
                    sn[0][sn[1]] = tmp
    gsl_matrix_set(A, 0, 0, a)
    gsl_matrix_set(A, 0, 1, b)
    gsl_matrix_set(A, 1, 0, c)
    gsl_matrix_set(A, 1, 1, d)
from ..blas.blas import gsl_blas_drot
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.householder import gsl_linalg_householder_hm, gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_complex_set
from ..vector.view import gsl_vector_view_array
