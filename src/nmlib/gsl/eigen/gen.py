"""Translated from eigen/gen.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _ainc, _fdiv, _floor, _hypot, _int, _sqrt
from .._types import _gsl_matrix_view, _gsl_vector_view, gsl_eigen_gen_workspace

def gsl_eigen_gen_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_gen_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.max_iterations = 30 * n
    w.n_evals = 0
    w.n_iter = 0
    w.needtop = 0
    w.atol = 0.0
    w.btol = 0.0
    w.ascale = 0.0
    w.bscale = 0.0
    w.eshift = 0.0
    w.H = None
    w.R = None
    w.compute_s = 0
    w.compute_t = 0
    w.Q = None
    w.Z = None
    w.work = gsl_vector_alloc(n)
    if w.work is None:
        gsl_eigen_gen_free(w)
        gsl_error('failed to allocate space for additional workspace', 8)
        return None
    return w

def gsl_eigen_gen_free(w):
    if not w is not None:
        return
    if w.work is not None:
        gsl_vector_free(w.work)

def gsl_eigen_gen_params(compute_s, compute_t, balance, w):
    w.compute_s = compute_s
    w.compute_t = compute_t

def gsl_eigen_gen(A, B, alpha, beta, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif N != B.size1 or N != B.size2:
        gsl_error('B matrix dimensions must match A', 19)
        return 19
    elif alpha.size != N or beta.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif w.size != N:
        gsl_error('matrix size does not match workspace', 19)
        return 19
    else:
        gsl_linalg_hesstri_decomp(A, B, w.Q, w.Z, w.work)
        w.H = A
        w.R = B
        w.n_evals = 0
        w.n_iter = 0
        w.eshift = 0.0
        w.needtop = 1 if ((w.Q is not None or w.Z is not None) or w.compute_t) or w.compute_s else 0
        anorm = normF(A)
        bnorm = normF(B)
        w.atol = 2.2250738585072014e-308 if 2.2250738585072014e-308 > 2.220446049250313e-16 * anorm else 2.220446049250313e-16 * anorm
        w.btol = 2.2250738585072014e-308 if 2.2250738585072014e-308 > 2.220446049250313e-16 * bnorm else 2.220446049250313e-16 * bnorm
        w.ascale = _fdiv(1.0, 2.2250738585072014e-308 if 2.2250738585072014e-308 > anorm else anorm)
        w.bscale = _fdiv(1.0, 2.2250738585072014e-308 if 2.2250738585072014e-308 > bnorm else bnorm)
        gen_schur_decomp(A, B, alpha, beta, w)
        if w.n_evals != N:
            return 11
        return 0

def gsl_eigen_gen_QZ(A, B, alpha, beta, Q, Z, w):
    if Q is not None and (A.size1 != Q.size1 or A.size1 != Q.size2):
        gsl_error('Q matrix has wrong dimensions', 19)
        return 19
    elif Z is not None and (A.size1 != Z.size1 or A.size1 != Z.size2):
        gsl_error('Z matrix has wrong dimensions', 19)
        return 19
    else:
        w.Q = Q
        w.Z = Z
        s = gsl_eigen_gen(A, B, alpha, beta, w)
        w.Q = None
        w.Z = None
        return s

def gen_schur_decomp(H, R, alpha, beta, w):
    h = _gsl_matrix_view()
    r = _gsl_matrix_view()
    vh = _gsl_matrix_view()
    vr = _gsl_matrix_view()
    z1 = [0.0, 0.0]
    z2 = [0.0, 0.0]
    a = [0.0]
    b = [0.0]
    flag = [0]
    N = H.size1
    h = gsl_matrix_submatrix(H, 0, 0, N, N)
    r = gsl_matrix_submatrix(R, 0, 0, N, N)
    while N > 1 and _ainc(w, 'n_iter', 1, 1) < w.max_iterations:
        q = gen_search_small_elements(h.matrix, r.matrix, (flag, 0), w)
        if flag[0] == 0:
            s = gen_qzstep(h.matrix, r.matrix, w)
            if s == -2:
                s = gen_schur_standardize2(h.matrix, r.matrix, (z1, 0), (z2, 0), (a, 0), (b, 0), w)
                if s != 0:
                    continue
                gen_store_eigval2(h.matrix, (z1, 0), a[0], (z2, 0), b[0], alpha, beta, w)
                N = 0
            continue
        elif flag[0] == 2:
            if q == 0:
                gen_tri_split_top(h.matrix, r.matrix, w)
            else:
                if q != N - 1 & 18446744073709551615:
                    gen_tri_chase_zero(h.matrix, r.matrix, q, w)
                gen_tri_zero_H(h.matrix, r.matrix, w)
            continue
        if q == N - 1 & 18446744073709551615:
            vh = gsl_matrix_submatrix(h.matrix, q, q, 1, 1)
            vr = gsl_matrix_submatrix(r.matrix, q, q, 1, 1)
            gen_schur_standardize1(vh.matrix, vr.matrix, (a, 0), (b, 0), w)
            gen_store_eigval1(vh.matrix, a[0], b[0], alpha, beta, w)
            N = N - 1 & 18446744073709551615
            h = gsl_matrix_submatrix(h.matrix, 0, 0, N, N)
            r = gsl_matrix_submatrix(r.matrix, 0, 0, N, N)
        elif q == N - 2 & 18446744073709551615:
            vh = gsl_matrix_submatrix(h.matrix, q, q, 2, 2)
            vr = gsl_matrix_submatrix(r.matrix, q, q, 2, 2)
            s = gen_schur_standardize2(vh.matrix, vr.matrix, (z1, 0), (z2, 0), (a, 0), (b, 0), w)
            if s != 0:
                gen_schur_decomp(vh.matrix, vr.matrix, alpha, beta, w)
            else:
                gen_store_eigval2(vh.matrix, (z1, 0), a[0], (z2, 0), b[0], alpha, beta, w)
            N = N - 2 & 18446744073709551615
            h = gsl_matrix_submatrix(h.matrix, 0, 0, N, N)
            r = gsl_matrix_submatrix(r.matrix, 0, 0, N, N)
        elif q == 1:
            vh = gsl_matrix_submatrix(h.matrix, 0, 0, 1, 1)
            vr = gsl_matrix_submatrix(r.matrix, 0, 0, 1, 1)
            gen_schur_standardize1(vh.matrix, vr.matrix, (a, 0), (b, 0), w)
            gen_store_eigval1(vh.matrix, a[0], b[0], alpha, beta, w)
            N = N - 1 & 18446744073709551615
            h = gsl_matrix_submatrix(h.matrix, 1, 1, N, N)
            r = gsl_matrix_submatrix(r.matrix, 1, 1, N, N)
        elif q == 2:
            vh = gsl_matrix_submatrix(h.matrix, 0, 0, 2, 2)
            vr = gsl_matrix_submatrix(r.matrix, 0, 0, 2, 2)
            s = gen_schur_standardize2(vh.matrix, vr.matrix, (z1, 0), (z2, 0), (a, 0), (b, 0), w)
            if s != 0:
                gen_schur_decomp(vh.matrix, vr.matrix, alpha, beta, w)
            else:
                gen_store_eigval2(vh.matrix, (z1, 0), a[0], (z2, 0), b[0], alpha, beta, w)
            N = N - 2 & 18446744073709551615
            h = gsl_matrix_submatrix(h.matrix, 2, 2, N, N)
            r = gsl_matrix_submatrix(r.matrix, 2, 2, N, N)
        else:
            vh = gsl_matrix_submatrix(h.matrix, q, q, N - q & 18446744073709551615, N - q & 18446744073709551615)
            vr = gsl_matrix_submatrix(r.matrix, q, q, N - q & 18446744073709551615, N - q & 18446744073709551615)
            gen_schur_decomp(vh.matrix, vr.matrix, alpha, beta, w)
            vh = gsl_matrix_submatrix(h.matrix, 0, 0, q, q)
            vr = gsl_matrix_submatrix(r.matrix, 0, 0, q, q)
            gen_schur_decomp(vh.matrix, vr.matrix, alpha, beta, w)
            N = 0
    if N == 1:
        gen_schur_standardize1(h.matrix, r.matrix, (a, 0), (b, 0), w)
        gen_store_eigval1(h.matrix, a[0], b[0], alpha, beta, w)

def gen_qzstep(H, R, w):
    N = H.size1
    vh = _gsl_matrix_view()
    vr = _gsl_matrix_view()
    wr1 = [0.0]
    wr2 = [0.0]
    wi = [0.0]
    scale1 = [0.0]
    scale2 = [0.0]
    cs = [0.0]
    sn = [0.0]
    xv = _gsl_vector_view()
    yv = _gsl_vector_view()
    top = 0
    if w.n_iter % 10 == 0:
        if 2.2250738585072014e-308 * w.max_iterations * abs(H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)]) < abs(R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)]):
            w.eshift += _fdiv(H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)], R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)])
        else:
            w.eshift += _fdiv(1.0, 2.2250738585072014e-308 * w.max_iterations)
        if w.eshift < 2.220446049250313e-16 and 2.2250738585072014e-308 * w.max_iterations * abs(H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)]) < abs(R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)]):
            w.eshift = _fdiv(1.736 * (w.ascale * H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)]), w.bscale * R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)])
        scale1[0] = 1.0
        wr1[0] = w.eshift
    else:
        vh = gsl_matrix_submatrix(H, N - 2 & 18446744073709551615, N - 2 & 18446744073709551615, 2, 2)
        vr = gsl_matrix_submatrix(R, N - 2 & 18446744073709551615, N - 2 & 18446744073709551615, 2, 2)
        gsl_schur_gen_eigvals(vh.matrix, vr.matrix, (wr1, 0), (wr2, 0), (wi, 0), (scale1, 0), (scale2, 0))
        if wi[0] != 0.0:
            if N == 2:
                return -2
            else:
                gen_qzstep_d(H, R, w)
            return 0
    temp = (w.ascale if w.ascale < 1.0 else 1.0) * 2.247116418577895e+307
    if scale1[0] > temp:
        scale = temp / scale1[0] if scale1[0] else _fdiv(temp, scale1[0])
    else:
        scale = 1.0
    temp = (w.bscale if w.bscale < 1.0 else 1.0) * 2.247116418577895e+307
    if abs(wr1[0]) > temp:
        scale = scale if scale < _fdiv(temp, abs(wr1[0])) else _fdiv(temp, abs(wr1[0]))
    scale1[0] *= scale
    wr1[0] *= scale
    if w.needtop:
        top = gen_get_submatrix(w.H, H)
    temp = scale1[0] * H.data[0][H.data[1] + 0 * H.tda + 0] - wr1[0] * R.data[0][R.data[1] + 0 * R.tda + 0]
    temp2 = scale1[0] * H.data[0][H.data[1] + 1 * H.tda + 0]
    gsl_linalg_givens(temp, temp2, (cs, 0), (sn, 0))
    sn[0] = -sn[0]
    for j in range(N - 1 & 18446744073709551615):
        if j > 0:
            temp = H.data[0][H.data[1] + j * H.tda + (j - 1 & 18446744073709551615)]
            temp2 = H.data[0][H.data[1] + (j + 1) * H.tda + (j - 1 & 18446744073709551615)]
            gsl_linalg_givens(temp, temp2, (cs, 0), (sn, 0))
            sn[0] = -sn[0]
            temp = cs[0] * H.data[0][H.data[1] + j * H.tda + (j - 1 & 18446744073709551615)] + sn[0] * H.data[0][H.data[1] + (j + 1) * H.tda + (j - 1 & 18446744073709551615)]
            gsl_matrix_set(H, j, j - 1 & 18446744073709551615, temp)
            gsl_matrix_set(H, j + 1, j - 1 & 18446744073709551615, 0.0)
        if w.compute_s:
            xv = gsl_matrix_subrow(w.H, top + j, top + j, w.size - top - j & 18446744073709551615)
            yv = gsl_matrix_subrow(w.H, top + j + 1, top + j, w.size - top - j & 18446744073709551615)
        else:
            xv = gsl_matrix_subrow(H, j, j, N - j & 18446744073709551615)
            yv = gsl_matrix_subrow(H, j + 1, j, N - j & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if w.compute_t:
            xv = gsl_matrix_subrow(w.R, top + j, top + j, w.size - top - j & 18446744073709551615)
            yv = gsl_matrix_subrow(w.R, top + j + 1, top + j, w.size - top - j & 18446744073709551615)
        else:
            xv = gsl_matrix_subrow(R, j, j, N - j & 18446744073709551615)
            yv = gsl_matrix_subrow(R, j + 1, j, N - j & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if w.Q is not None:
            xv = gsl_matrix_column(w.Q, top + j)
            yv = gsl_matrix_column(w.Q, top + j + 1)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        temp = R.data[0][R.data[1] + (j + 1) * R.tda + (j + 1)]
        temp2 = R.data[0][R.data[1] + (j + 1) * R.tda + j]
        gsl_linalg_givens(temp, temp2, (cs, 0), (sn, 0))
        rows = j + 3 if j + 3 < N else N
        if w.compute_s:
            xv = gsl_matrix_subcolumn(w.H, top + j, 0, top + rows)
            yv = gsl_matrix_subcolumn(w.H, top + j + 1, 0, top + rows)
        else:
            xv = gsl_matrix_subcolumn(H, j, 0, rows)
            yv = gsl_matrix_subcolumn(H, j + 1, 0, rows)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        rows = j + 2 if j + 2 < N else N
        if w.compute_t:
            xv = gsl_matrix_subcolumn(w.R, top + j, 0, top + rows)
            yv = gsl_matrix_subcolumn(w.R, top + j + 1, 0, top + rows)
        else:
            xv = gsl_matrix_subcolumn(R, j, 0, rows)
            yv = gsl_matrix_subcolumn(R, j + 1, 0, rows)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if w.Z is not None:
            xv = gsl_matrix_column(w.Z, top + j)
            yv = gsl_matrix_column(w.Z, top + j + 1)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    return 0

def gen_qzstep_d(H, R, w):
    N = H.size1
    dat = [0.0] * 3
    v2 = _gsl_vector_view()
    v3 = _gsl_vector_view()
    m = _gsl_matrix_view()
    top = 0
    v2 = gsl_vector_view_array((dat, 0), 2)
    v3 = gsl_vector_view_array((dat, 0), 3)
    if w.needtop:
        top = gen_get_submatrix(w.H, H)
    ABMM = _fdiv(w.ascale * H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)], w.bscale * R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)])
    ABNN = _fdiv(w.ascale * H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)], w.bscale * R.data[0][R.data[1] + (N - 1 & 18446744073709551615) * R.tda + (N - 1 & 18446744073709551615)])
    AB11 = _fdiv(w.ascale * H.data[0][H.data[1] + 0 * H.tda + 0], w.bscale * R.data[0][R.data[1] + 0 * R.tda + 0])
    AB22 = _fdiv(w.ascale * H.data[0][H.data[1] + 1 * H.tda + 1], w.bscale * R.data[0][R.data[1] + 1 * R.tda + 1])
    AMNBNN = _fdiv(w.ascale * H.data[0][H.data[1] + (N - 2 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)], w.bscale * R.data[0][R.data[1] + (N - 1 & 18446744073709551615) * R.tda + (N - 1 & 18446744073709551615)])
    ANMBMM = _fdiv(w.ascale * H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)], w.bscale * R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)])
    BMNBNN = _fdiv(R.data[0][R.data[1] + (N - 2 & 18446744073709551615) * R.tda + (N - 1 & 18446744073709551615)], R.data[0][R.data[1] + (N - 1 & 18446744073709551615) * R.tda + (N - 1 & 18446744073709551615)])
    A21B11 = _fdiv(w.ascale * H.data[0][H.data[1] + 1 * H.tda + 0], w.bscale * R.data[0][R.data[1] + 0 * R.tda + 0])
    A12B22 = _fdiv(w.ascale * H.data[0][H.data[1] + 0 * H.tda + 1], w.bscale * R.data[0][R.data[1] + 1 * R.tda + 1])
    A32B22 = _fdiv(w.ascale * H.data[0][H.data[1] + 2 * H.tda + 1], w.bscale * R.data[0][R.data[1] + 1 * R.tda + 1])
    B12B22 = _fdiv(R.data[0][R.data[1] + 0 * R.tda + 1], R.data[0][R.data[1] + 1 * R.tda + 1])
    dat[0] = (ABMM - AB11) * (ABNN - AB11) - AMNBNN * ANMBMM + ANMBMM * BMNBNN * AB11 + (A12B22 - AB11 * B12B22) * A21B11
    dat[1] = (AB22 - AB11 - A21B11 * B12B22 - (ABMM - AB11) - (ABNN - AB11) + ANMBMM * BMNBNN) * A21B11
    dat[2] = A32B22 * A21B11
    scale = abs(dat[0]) + abs(dat[1]) + abs(dat[2])
    if scale != 0.0:
        dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
        dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
        dat[2] = dat[2] / scale if scale else _fdiv(dat[2], scale)
    for j in range(N - 2 & 18446744073709551615):
        r = j + 4 if j + 4 < N else N
        tau = gsl_linalg_householder_transform(v3.vector)
        if tau != 0.0:
            q = (0 if 0 > j - 1 else j - 1) & 18446744073709551615
            if w.compute_s:
                m = gsl_matrix_submatrix(w.H, top + j, top + q, 3, w.size - top - q & 18446744073709551615)
                gsl_linalg_householder_hm(tau, v3.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(H, j, q, 3, N - q & 18446744073709551615)
                gsl_linalg_householder_hm(tau, v3.vector, m.matrix)
            if w.compute_t:
                m = gsl_matrix_submatrix(w.R, top + j, top + j, 3, w.size - top - j & 18446744073709551615)
                gsl_linalg_householder_hm(tau, v3.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(R, j, j, 3, N - j & 18446744073709551615)
                gsl_linalg_householder_hm(tau, v3.vector, m.matrix)
            if w.Q is not None:
                m = gsl_matrix_submatrix(w.Q, 0, top + j, w.size, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
        dat[0] = R.data[0][R.data[1] + (j + 2) * R.tda + (j + 2)]
        dat[1] = R.data[0][R.data[1] + (j + 2) * R.tda + j]
        dat[2] = R.data[0][R.data[1] + (j + 2) * R.tda + (j + 1)]
        scale = abs(dat[0]) + abs(dat[1]) + abs(dat[2])
        if scale != 0.0:
            dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
            dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
            dat[2] = dat[2] / scale if scale else _fdiv(dat[2], scale)
        tau = gsl_linalg_householder_transform(v3.vector)
        if tau != 0.0:
            tmp = v3.vector.data[0][v3.vector.data[1] + 1 * v3.vector.stride]
            gsl_vector_set(v3.vector, 1, v3.vector.data[0][v3.vector.data[1] + 2 * v3.vector.stride] / tmp if tmp else _fdiv(v3.vector.data[0][v3.vector.data[1] + 2 * v3.vector.stride], tmp))
            gsl_vector_set(v3.vector, 2, 1.0 / tmp if tmp else _fdiv(1.0, tmp))
            tau *= tmp * tmp
            if w.compute_s:
                m = gsl_matrix_submatrix(w.H, 0, top + j, top + r, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(H, 0, j, r, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
            if w.compute_t:
                m = gsl_matrix_submatrix(w.R, 0, top + j, top + j + 3, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(R, 0, j, j + 3, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
            if w.Z is not None:
                m = gsl_matrix_submatrix(w.Z, 0, top + j, w.size, 3)
                gsl_linalg_householder_mh(tau, v3.vector, m.matrix)
        dat[0] = R.data[0][R.data[1] + (j + 1) * R.tda + (j + 1)]
        dat[1] = R.data[0][R.data[1] + (j + 1) * R.tda + j]
        scale = abs(dat[0]) + abs(dat[1])
        if scale != 0.0:
            dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
            dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
        tau = gsl_linalg_householder_transform(v2.vector)
        if tau != 0.0:
            tmp = v2.vector.data[0][v2.vector.data[1] + 1 * v2.vector.stride]
            gsl_vector_set(v2.vector, 1, 1.0 / tmp if tmp else _fdiv(1.0, tmp))
            tau *= tmp * tmp
            if w.compute_s:
                m = gsl_matrix_submatrix(w.H, 0, top + j, top + r, 2)
                gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(H, 0, j, r, 2)
                gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
            if w.compute_t:
                m = gsl_matrix_submatrix(w.R, 0, top + j, top + j + 3, 2)
                gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
            else:
                m = gsl_matrix_submatrix(R, 0, j, j + 3, 2)
                gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
            if w.Z is not None:
                m = gsl_matrix_submatrix(w.Z, 0, top + j, w.size, 2)
                gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
        dat[0] = H.data[0][H.data[1] + (j + 1) * H.tda + j]
        dat[1] = H.data[0][H.data[1] + (j + 2) * H.tda + j]
        if j < N - 3 & 18446744073709551615:
            dat[2] = H.data[0][H.data[1] + (j + 3) * H.tda + j]
        scale = abs(dat[0]) + abs(dat[1]) + abs(dat[2])
        if scale != 0.0:
            dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
            dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
            dat[2] = dat[2] / scale if scale else _fdiv(dat[2], scale)
    scale = abs(dat[0]) + abs(dat[1])
    if scale != 0.0:
        dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
        dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
    tau = gsl_linalg_householder_transform(v2.vector)
    if w.compute_s:
        m = gsl_matrix_submatrix(w.H, top + N - 2 & 18446744073709551615, top + N - 3 & 18446744073709551615, 2, w.size - top - N + 3 & 18446744073709551615)
        gsl_linalg_householder_hm(tau, v2.vector, m.matrix)
    else:
        m = gsl_matrix_submatrix(H, N - 2 & 18446744073709551615, N - 3 & 18446744073709551615, 2, 3)
        gsl_linalg_householder_hm(tau, v2.vector, m.matrix)
    if w.compute_t:
        m = gsl_matrix_submatrix(w.R, top + N - 2 & 18446744073709551615, top + N - 2 & 18446744073709551615, 2, w.size - top - N + 2 & 18446744073709551615)
        gsl_linalg_householder_hm(tau, v2.vector, m.matrix)
    else:
        m = gsl_matrix_submatrix(R, N - 2 & 18446744073709551615, N - 2 & 18446744073709551615, 2, 2)
        gsl_linalg_householder_hm(tau, v2.vector, m.matrix)
    if w.Q is not None:
        m = gsl_matrix_submatrix(w.Q, 0, top + N - 2 & 18446744073709551615, w.size, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
    dat[0] = R.data[0][R.data[1] + (N - 1 & 18446744073709551615) * R.tda + (N - 1 & 18446744073709551615)]
    dat[1] = R.data[0][R.data[1] + (N - 1 & 18446744073709551615) * R.tda + (N - 2 & 18446744073709551615)]
    scale = abs(dat[0]) + abs(dat[1])
    if scale != 0.0:
        dat[0] = dat[0] / scale if scale else _fdiv(dat[0], scale)
        dat[1] = dat[1] / scale if scale else _fdiv(dat[1], scale)
    tau = gsl_linalg_householder_transform(v2.vector)
    tmp = v2.vector.data[0][v2.vector.data[1] + 1 * v2.vector.stride]
    gsl_vector_set(v2.vector, 1, 1.0 / tmp if tmp else _fdiv(1.0, tmp))
    tau *= tmp * tmp
    if w.compute_s:
        m = gsl_matrix_submatrix(w.H, 0, top + N - 2 & 18446744073709551615, top + N, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
    else:
        m = gsl_matrix_submatrix(H, 0, N - 2 & 18446744073709551615, N, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
    if w.compute_t:
        m = gsl_matrix_submatrix(w.R, 0, top + N - 2 & 18446744073709551615, top + N, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
    else:
        m = gsl_matrix_submatrix(R, 0, N - 2 & 18446744073709551615, N, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)
    if w.Z is not None:
        m = gsl_matrix_submatrix(w.Z, 0, top + N - 2 & 18446744073709551615, w.size, 2)
        gsl_linalg_householder_mh(tau, v2.vector, m.matrix)

def gen_tri_split_top(H, R, w):
    N = H.size1
    top = 0
    cs = [0.0]
    sn = [0.0]
    xv = _gsl_vector_view()
    yv = _gsl_vector_view()
    if w.needtop:
        top = gen_get_submatrix(w.H, H)
    j = 0
    gsl_linalg_givens(H.data[0][H.data[1] + j * H.tda + j], H.data[0][H.data[1] + (j + 1) * H.tda + j], (cs, 0), (sn, 0))
    sn[0] = -sn[0]
    if w.compute_s:
        xv = gsl_matrix_subrow(w.H, top + j, top, w.size - top & 18446744073709551615)
        yv = gsl_matrix_subrow(w.H, top + j + 1, top, w.size - top & 18446744073709551615)
    else:
        xv = gsl_matrix_row(H, j)
        yv = gsl_matrix_row(H, j + 1)
    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    gsl_matrix_set(H, j + 1, j, 0.0)
    if w.compute_t:
        xv = gsl_matrix_subrow(w.R, top + j, top + 1, w.size - top - 1 & 18446744073709551615)
        yv = gsl_matrix_subrow(w.R, top + j + 1, top + 1, w.size - top - 1 & 18446744073709551615)
    else:
        xv = gsl_matrix_subrow(R, j, 1, N - 1 & 18446744073709551615)
        yv = gsl_matrix_subrow(R, j + 1, 1, N - 1 & 18446744073709551615)
    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    if w.Q is not None:
        xv = gsl_matrix_column(w.Q, top + j)
        yv = gsl_matrix_column(w.Q, top + j + 1)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])

def gen_tri_chase_zero(H, R, q, w):
    N = H.size1
    top = 0
    cs = [0.0]
    sn = [0.0]
    xv = _gsl_vector_view()
    yv = _gsl_vector_view()
    if w.needtop:
        top = gen_get_submatrix(w.H, H)
    for j in range(q, N - 1 & 18446744073709551615):
        gsl_linalg_givens(R.data[0][R.data[1] + j * R.tda + (j + 1)], R.data[0][R.data[1] + (j + 1) * R.tda + (j + 1)], (cs, 0), (sn, 0))
        sn[0] = -sn[0]
        if w.compute_t:
            xv = gsl_matrix_subrow(w.R, top + j, top + j + 1, w.size - top - j - 1 & 18446744073709551615)
            yv = gsl_matrix_subrow(w.R, top + j + 1, top + j + 1, w.size - top - j - 1 & 18446744073709551615)
        else:
            xv = gsl_matrix_subrow(R, j, j + 1, N - j - 1 & 18446744073709551615)
            yv = gsl_matrix_subrow(R, j + 1, j + 1, N - j - 1 & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        gsl_matrix_set(R, j + 1, j + 1, 0.0)
        if w.compute_s:
            xv = gsl_matrix_subrow(w.H, top + j, top + j - 1 & 18446744073709551615, w.size - top - j + 1 & 18446744073709551615)
            yv = gsl_matrix_subrow(w.H, top + j + 1, top + j - 1 & 18446744073709551615, w.size - top - j + 1 & 18446744073709551615)
        else:
            xv = gsl_matrix_subrow(H, j, j - 1 & 18446744073709551615, N - j + 1 & 18446744073709551615)
            yv = gsl_matrix_subrow(H, j + 1, j - 1 & 18446744073709551615, N - j + 1 & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if w.Q is not None:
            xv = gsl_matrix_column(w.Q, top + j)
            yv = gsl_matrix_column(w.Q, top + j + 1)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        gsl_linalg_givens(H.data[0][H.data[1] + (j + 1) * H.tda + j], H.data[0][H.data[1] + (j + 1) * H.tda + (j - 1 & 18446744073709551615)], (cs, 0), (sn, 0))
        sn[0] = -sn[0]
        if w.compute_s:
            xv = gsl_matrix_subcolumn(w.H, top + j, 0, top + j + 2)
            yv = gsl_matrix_subcolumn(w.H, top + j - 1 & 18446744073709551615, 0, top + j + 2)
        else:
            xv = gsl_matrix_subcolumn(H, j, 0, j + 2)
            yv = gsl_matrix_subcolumn(H, j - 1 & 18446744073709551615, 0, j + 2)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        gsl_matrix_set(H, j + 1, j - 1 & 18446744073709551615, 0.0)
        if w.compute_t:
            xv = gsl_matrix_subcolumn(w.R, top + j, 0, top + j + 1)
            yv = gsl_matrix_subcolumn(w.R, top + j - 1 & 18446744073709551615, 0, top + j + 1)
        else:
            xv = gsl_matrix_subcolumn(R, j, 0, j + 1)
            yv = gsl_matrix_subcolumn(R, j - 1 & 18446744073709551615, 0, j + 1)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
        if w.Z is not None:
            xv = gsl_matrix_column(w.Z, top + j)
            yv = gsl_matrix_column(w.Z, top + j - 1 & 18446744073709551615)
            gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])

def gen_tri_zero_H(H, R, w):
    N = H.size1
    top = 0
    cs = [0.0]
    sn = [0.0]
    xv = _gsl_vector_view()
    yv = _gsl_vector_view()
    if w.needtop:
        top = gen_get_submatrix(w.H, H)
    gsl_linalg_givens(H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 1 & 18446744073709551615)], H.data[0][H.data[1] + (N - 1 & 18446744073709551615) * H.tda + (N - 2 & 18446744073709551615)], (cs, 0), (sn, 0))
    sn[0] = -sn[0]
    if w.compute_s:
        xv = gsl_matrix_subcolumn(w.H, top + N - 1 & 18446744073709551615, 0, top + N)
        yv = gsl_matrix_subcolumn(w.H, top + N - 2 & 18446744073709551615, 0, top + N)
    else:
        xv = gsl_matrix_column(H, N - 1 & 18446744073709551615)
        yv = gsl_matrix_column(H, N - 2 & 18446744073709551615)
    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    gsl_matrix_set(H, N - 1 & 18446744073709551615, N - 2 & 18446744073709551615, 0.0)
    if w.compute_t:
        xv = gsl_matrix_subcolumn(w.R, top + N - 1 & 18446744073709551615, 0, top + N - 1 & 18446744073709551615)
        yv = gsl_matrix_subcolumn(w.R, top + N - 2 & 18446744073709551615, 0, top + N - 1 & 18446744073709551615)
    else:
        xv = gsl_matrix_subcolumn(R, N - 1 & 18446744073709551615, 0, N - 1 & 18446744073709551615)
        yv = gsl_matrix_subcolumn(R, N - 2 & 18446744073709551615, 0, N - 1 & 18446744073709551615)
    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
    if w.Z is not None:
        xv = gsl_matrix_column(w.Z, top + N - 1 & 18446744073709551615)
        yv = gsl_matrix_column(w.Z, top + N - 2 & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])

def gen_search_small_elements(H, R, flag, w):
    N = H.size1
    pass1 = 0
    pass2 = 0
    for k in range(N - 1, 0 - 1, -1):
        i = k & 18446744073709551615
        if i != 0 and abs(H.data[0][H.data[1] + i * H.tda + (i - 1 & 18446744073709551615)]) <= w.atol:
            gsl_matrix_set(H, i, i - 1 & 18446744073709551615, 0.0)
            pass1 = 1
        if abs(R.data[0][R.data[1] + i * R.tda + i]) < w.btol:
            gsl_matrix_set(R, i, i, 0.0)
            pass2 = 1
        if pass1 and (not pass2):
            flag[0][flag[1]] = 1
            return i
        elif not pass1 and pass2:
            flag[0][flag[1]] = 2
            return i
        elif pass1 and pass2:
            flag[0][flag[1]] = 3
            return i
    flag[0][flag[1]] = 0
    return 0

def gen_schur_standardize1(A, B, alphar, beta, w):
    top = 0
    if B.data[0][B.data[1] + 0 * B.tda + 0] < 0.0:
        if w.needtop:
            top = gen_get_submatrix(w.H, A)
        if w.compute_t:
            for i in range(top + 1):
                gsl_matrix_set(w.R, i, top, -w.R.data[0][w.R.data[1] + i * w.R.tda + top])
        else:
            gsl_matrix_set(B, 0, 0, -B.data[0][B.data[1] + 0 * B.tda + 0])
        if w.compute_s:
            for i in range(top + 1):
                gsl_matrix_set(w.H, i, top, -w.H.data[0][w.H.data[1] + i * w.H.tda + top])
        else:
            gsl_matrix_set(A, 0, 0, -A.data[0][A.data[1] + 0 * A.tda + 0])
        if w.Z is not None:
            for i in range(w.size):
                gsl_matrix_set(w.Z, i, top, -w.Z.data[0][w.Z.data[1] + i * w.Z.tda + top])
    alphar[0][alphar[1]] = A.data[0][A.data[1] + 0 * A.tda + 0]
    beta[0][beta[1]] = B.data[0][B.data[1] + 0 * B.tda + 0]
    return 0

def gen_schur_standardize2(A, B, alpha1, alpha2, beta1, beta2, w):
    datB = [0.0] * 4
    datV = [0.0] * 4
    datS = [0.0] * 2
    work = [0.0] * 2
    uv = gsl_matrix_view_array((datB, 0), 2, 2)
    vv = gsl_matrix_view_array((datV, 0), 2, 2)
    sv = gsl_vector_view_array((datS, 0), 2)
    wv = gsl_vector_view_array((work, 0), 2)
    top = 0
    xv = _gsl_vector_view()
    yv = _gsl_vector_view()
    if w.needtop:
        top = gen_get_submatrix(w.H, A)
    gsl_matrix_memcpy(uv.matrix, B)
    gsl_linalg_SV_decomp(uv.matrix, vv.matrix, sv.vector, wv.vector)
    det = vv.matrix.data[0][vv.matrix.data[1] + 0 * vv.matrix.tda + 0] * vv.matrix.data[0][vv.matrix.data[1] + 1 * vv.matrix.tda + 1] - vv.matrix.data[0][vv.matrix.data[1] + 0 * vv.matrix.tda + 1] * vv.matrix.data[0][vv.matrix.data[1] + 1 * vv.matrix.tda + 0]
    if det < 0.0:
        datS[1] = -datS[1]
    cr = vv.matrix.data[0][vv.matrix.data[1] + 0 * vv.matrix.tda + 0]
    sr = vv.matrix.data[0][vv.matrix.data[1] + 1 * vv.matrix.tda + 0]
    det = uv.matrix.data[0][uv.matrix.data[1] + 0 * uv.matrix.tda + 0] * uv.matrix.data[0][uv.matrix.data[1] + 1 * uv.matrix.tda + 1] - uv.matrix.data[0][uv.matrix.data[1] + 0 * uv.matrix.tda + 1] * uv.matrix.data[0][uv.matrix.data[1] + 1 * uv.matrix.tda + 0]
    if det < 0.0:
        datS[1] = -datS[1]
    cl = uv.matrix.data[0][uv.matrix.data[1] + 0 * uv.matrix.tda + 0]
    sl = uv.matrix.data[0][uv.matrix.data[1] + 1 * uv.matrix.tda + 0]
    B11 = sv.vector.data[0][sv.vector.data[1] + 0 * sv.vector.stride]
    B22 = sv.vector.data[0][sv.vector.data[1] + 1 * sv.vector.stride]
    if B11 < 0.0:
        B11 = -B11
        B22 = -B22
        cr = -cr
        sr = -sr
    if w.compute_s:
        xv = gsl_matrix_subrow(w.H, top, top, w.size - top & 18446744073709551615)
        yv = gsl_matrix_subrow(w.H, top + 1, top, w.size - top & 18446744073709551615)
        gsl_blas_drot(xv.vector, yv.vector, cl, sl)
        xv = gsl_matrix_subcolumn(w.H, top, 0, top + 2)
        yv = gsl_matrix_subcolumn(w.H, top + 1, 0, top + 2)
        gsl_blas_drot(xv.vector, yv.vector, cr, sr)
    else:
        xv = gsl_matrix_row(A, 0)
        yv = gsl_matrix_row(A, 1)
        gsl_blas_drot(xv.vector, yv.vector, cl, sl)
        xv = gsl_matrix_column(A, 0)
        yv = gsl_matrix_column(A, 1)
        gsl_blas_drot(xv.vector, yv.vector, cr, sr)
    if w.compute_t:
        if top != w.size - 2 & 18446744073709551615:
            xv = gsl_matrix_subrow(w.R, top, top + 2, w.size - top - 2 & 18446744073709551615)
            yv = gsl_matrix_subrow(w.R, top + 1, top + 2, w.size - top - 2 & 18446744073709551615)
            gsl_blas_drot(xv.vector, yv.vector, cl, sl)
        if top != 0:
            xv = gsl_matrix_subcolumn(w.R, top, 0, top)
            yv = gsl_matrix_subcolumn(w.R, top + 1, 0, top)
            gsl_blas_drot(xv.vector, yv.vector, cr, sr)
    if w.Q is not None:
        xv = gsl_matrix_column(w.Q, top)
        yv = gsl_matrix_column(w.Q, top + 1)
        gsl_blas_drot(xv.vector, yv.vector, cl, sl)
    if w.Z is not None:
        xv = gsl_matrix_column(w.Z, top)
        yv = gsl_matrix_column(w.Z, top + 1)
        gsl_blas_drot(xv.vector, yv.vector, cr, sr)
    gsl_matrix_set(B, 0, 0, B11)
    gsl_matrix_set(B, 0, 1, 0.0)
    gsl_matrix_set(B, 1, 0, 0.0)
    gsl_matrix_set(B, 1, 1, B22)
    if B22 < 0.0:
        if w.compute_s:
            for i in range(top + 2):
                gsl_matrix_set(w.H, i, top + 1, -w.H.data[0][w.H.data[1] + i * w.H.tda + (top + 1)])
        else:
            gsl_matrix_set(A, 0, 1, -A.data[0][A.data[1] + 0 * A.tda + 1])
            gsl_matrix_set(A, 1, 1, -A.data[0][A.data[1] + 1 * A.tda + 1])
        if w.compute_t:
            for i in range(top + 2):
                gsl_matrix_set(w.R, i, top + 1, -w.R.data[0][w.R.data[1] + i * w.R.tda + (top + 1)])
        else:
            gsl_matrix_set(B, 0, 1, -B.data[0][B.data[1] + 0 * B.tda + 1])
            gsl_matrix_set(B, 1, 1, -B.data[0][B.data[1] + 1 * B.tda + 1])
        if w.Z is not None:
            xv = gsl_matrix_column(w.Z, top + 1)
            gsl_vector_scale(xv.vector, -1.0)
    s = gen_compute_eigenvals(A, B, alpha1, alpha2, beta1, beta2)
    return s

def gen_compute_eigenvals(A, B, alpha1, alpha2, beta1, beta2):
    wr1 = [0.0]
    wr2 = [0.0]
    wi = [0.0]
    scale1 = [0.0]
    scale2 = [0.0]
    gsl_schur_gen_eigvals(A, B, (wr1, 0), (wr2, 0), (wi, 0), (scale1, 0), (scale2, 0))
    if wi[0] == 0.0:
        return -2
    s1inv = 1.0 / scale1[0] if scale1[0] else _fdiv(1.0, scale1[0])
    A11 = A.data[0][A.data[1] + 0 * A.tda + 0]
    A12 = A.data[0][A.data[1] + 0 * A.tda + 1]
    A21 = A.data[0][A.data[1] + 1 * A.tda + 0]
    A22 = A.data[0][A.data[1] + 1 * A.tda + 1]
    B11 = B.data[0][B.data[1] + 0 * B.tda + 0]
    B22 = B.data[0][B.data[1] + 1 * B.tda + 1]
    c11r = scale1[0] * A11 - wr1[0] * B11
    c11i = -wi[0] * B11
    c12 = scale1[0] * A12
    c21 = scale1[0] * A21
    c22r = scale1[0] * A22 - wr1[0] * B22
    c22i = -wi[0] * B22
    if abs(c11r) + abs(c11i) + abs(c12) > abs(c21) + abs(c22r) + abs(c22i):
        t1 = gsl_hypot3(c12, c11r, c11i)
        if t1 != 0.0:
            cz = c12 / t1 if t1 else _fdiv(c12, t1)
            szr = -c11r / t1 if t1 else _fdiv(-c11r, t1)
            szi = -c11i / t1 if t1 else _fdiv(-c11i, t1)
        else:
            cz = 0.0
            szr = 1.0
            szi = 0.0
    else:
        cz = _hypot(c22r, c22i)
        if cz <= 2.2250738585072014e-308:
            cz = 0.0
            szr = 1.0
            szi = 0.0
        else:
            tempr = c22r / cz if cz else _fdiv(c22r, cz)
            tempi = c22i / cz if cz else _fdiv(c22i, cz)
            t1 = _hypot(cz, c21)
            cz = cz / t1 if t1 else _fdiv(cz, t1)
            szr = -c21 * tempr / t1 if t1 else _fdiv(-c21 * tempr, t1)
            szi = c21 * tempi / t1 if t1 else _fdiv(c21 * tempi, t1)
    an = abs(A11) + abs(A12) + abs(A21) + abs(A22)
    bn = abs(B11) + abs(B22)
    wabs = abs(wr1[0]) + abs(wi[0])
    if scale1[0] * an > wabs * bn:
        cq = cz * B11
        if cq <= 2.2250738585072014e-308:
            cq = 0.0
            sqr = 1.0
            sqi = 0.0
        else:
            sqr = szr * B22
            sqi = -szi * B22
    else:
        a1r = cz * A11 + szr * A12
        a1i = szi * A12
        a2r = cz * A21 + szr * A22
        a2i = szi * A22
        cq = _hypot(a1r, a1i)
        if cq <= 2.2250738585072014e-308:
            cq = 0.0
            sqr = 1.0
            sqi = 0.0
        else:
            tempr = a1r / cq if cq else _fdiv(a1r, cq)
            tempi = a1i / cq if cq else _fdiv(a1i, cq)
            sqr = tempr * a2r + tempi * a2i
            sqi = tempi * a2r - tempr * a2i
    t1 = gsl_hypot3(cq, sqr, sqi)
    cq = cq / t1 if t1 else _fdiv(cq, t1)
    sqr = sqr / t1 if t1 else _fdiv(sqr, t1)
    sqi = sqi / t1 if t1 else _fdiv(sqi, t1)
    tempr = sqr * szr - sqi * szi
    tempi = sqr * szi + sqi * szr
    b1r = cq * cz * B11 + tempr * B22
    b1i = tempi * B22
    b1a = _hypot(b1r, b1i)
    b2r = cq * cz * B22 + tempr * B11
    b2i = -tempi * B11
    b2a = _hypot(b2r, b2i)
    beta1[0][beta1[1]] = b1a
    beta2[0][beta2[1]] = b2a
    alphar = wr1[0] * b1a * s1inv
    alphai = wi[0] * b1a * s1inv
    alpha1[0][alpha1[1]] = alphar
    alpha1[0][alpha1[1] + 1] = alphai
    alphar = wr1[0] * b2a * s1inv
    alphai = -(wi[0] * b2a) * s1inv
    alpha2[0][alpha2[1]] = alphar
    alpha2[0][alpha2[1] + 1] = alphai
    return 0

def gen_store_eigval1(H, a, b, alpha, beta, w):
    top = gen_get_submatrix(w.H, H)
    z = [0.0, 0.0]
    z[0] = a
    z[1] = 0.0
    gsl_vector_complex_set(alpha, top, z)
    gsl_vector_set(beta, top, b)
    w.n_evals = w.n_evals + 1
    w.n_iter = 0
    w.eshift = 0.0

def gen_store_eigval2(H, alpha1, beta1, alpha2, beta2, alpha, beta, w):
    top = gen_get_submatrix(w.H, H)
    gsl_vector_complex_set(alpha, top, alpha1[0][alpha1[1]:alpha1[1] + 2])
    gsl_vector_set(beta, top, beta1)
    gsl_vector_complex_set(alpha, top + 1, alpha2[0][alpha2[1]:alpha2[1] + 2])
    gsl_vector_set(beta, top + 1, beta2)
    w.n_evals = w.n_evals + 2
    w.n_iter = 0
    w.eshift = 0.0

def gen_get_submatrix(A, B):
    diff = B.data[1] - A.data[1] & 18446744073709551615
    ratio = _fdiv(float(diff), float(A.tda + 1))
    top = _int(_floor(ratio))
    return top

def normF(A):
    M = A.size1
    N = A.size2
    sum = 0.0
    scale = 0.0
    ssq = 1.0
    for i in range(M):
        for j in range(N):
            Aij = A.data[0][A.data[1] + i * A.tda + j]
            if Aij != 0.0:
                ax = abs(Aij)
                if scale < ax:
                    ssq = 1.0 + ssq * (scale / ax if ax else _fdiv(scale, ax)) * (scale / ax if ax else _fdiv(scale, ax))
                    scale = ax
                else:
                    ssq += (ax / scale if scale else _fdiv(ax, scale)) * (ax / scale if scale else _fdiv(ax, scale))
    sum = scale * _sqrt(ssq)
    return sum
from ..blas.blas import gsl_blas_drot
from .._err import gsl_error
from ..sys.hypot import gsl_hypot3
from ..linalg.svd import gsl_linalg_SV_decomp
from ..linalg.inline import gsl_linalg_givens
from ..linalg.hesstri import gsl_linalg_hesstri_decomp
from ..linalg.householder import gsl_linalg_householder_hm, gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.view import gsl_matrix_view_array
from ..eigen.schur import gsl_schur_gen_eigvals
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_complex_set, gsl_vector_get, gsl_vector_set
from ..vector.oper import gsl_vector_scale
from ..vector.view import gsl_vector_view_array
