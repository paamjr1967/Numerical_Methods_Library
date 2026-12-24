"""Translated from multifit/multireg.c of the GNU Scientific Library 2.9.
Copyright (C) 2015 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _log, _pow, _sqrt
from .._types import _gsl_matrix_view, _gsl_vector_view

def multifit_linear_solve(X, y, tol, lambda_, rank, c, rnorm, snorm, work):
    n = X.size1
    p = X.size2
    if n != work.n or p != work.p:
        gsl_error('observation matrix does not match workspace', 19)
        return 19
    elif n != y.size:
        gsl_error('number of observations in y does not match matrix', 19)
        return 19
    elif p != c.size:
        gsl_error('number of parameters c does not match matrix', 19)
        return 19
    elif tol <= 0.0:
        gsl_error('tolerance must be positive', 4)
        return 4
    else:
        lambda_sq = lambda_ * lambda_
        rho_ls = 0.0
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        Q = gsl_matrix_submatrix(work.Q, 0, 0, p, p)
        S = gsl_vector_subvector(work.S, 0, p)
        QSI = gsl_matrix_submatrix(work.QSI, 0, 0, p, p)
        xt = gsl_vector_subvector(work.xt, 0, p)
        D = gsl_vector_subvector(work.D, 0, p)
        t = gsl_vector_subvector(work.t, 0, n)
        gsl_blas_dgemv(112, 1.0, A.matrix, y, 0.0, xt.vector)
        if n > p:
            gsl_vector_memcpy(t.vector, y)
            gsl_blas_dgemv(111, -1.0, A.matrix, xt.vector, 1.0, t.vector)
            rho_ls = gsl_blas_dnrm2(t.vector)
        if lambda_ > 0.0:
            for j in range(p):
                sj = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                f = _fdiv(sj * sj, sj * sj + lambda_sq)
                ptr = gsl_vector_ptr(xt.vector, j)
                gsl_vector_set(D.vector, j, (1.0 - f) * ptr[0][ptr[1]])
                ptr[0][ptr[1]] *= _fdiv(sj, sj * sj + lambda_sq)
            gsl_blas_dgemv(111, 1.0, Q.matrix, xt.vector, 0.0, c)
            snorm[0][snorm[1]] = gsl_blas_dnrm2(c)
            rnorm[0][rnorm[1]] = gsl_blas_dnrm2(D.vector)
            if n > p:
                rnorm[0][rnorm[1]] = _sqrt(rnorm[0][rnorm[1]] * rnorm[0][rnorm[1]] + rho_ls * rho_ls)
            gsl_vector_set_all(D.vector, 1.0)
        else:
            gsl_matrix_memcpy(QSI.matrix, Q.matrix)
            s0 = S.vector.data[0][S.vector.data[1] + 0 * S.vector.stride]
            p_eff = 0
            for j in range(p):
                column = gsl_matrix_column(QSI.matrix, j)
                sj = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                if sj <= tol * s0:
                    alpha = 0.0
                else:
                    alpha = 1.0 / sj if sj else _fdiv(1.0, sj)
                    p_eff += 1
                gsl_vector_scale(column.vector, alpha)
            rank[0][rank[1]] = p_eff
            gsl_blas_dgemv(111, 1.0, QSI.matrix, xt.vector, 0.0, c)
            gsl_vector_div(c, D.vector)
            snorm[0][snorm[1]] = gsl_blas_dnrm2(c)
            rnorm[0][rnorm[1]] = rho_ls
        return 0

def gsl_multifit_linear_solve(lambda_, X, y, c, rnorm, snorm, work):
    rank = [0]
    status = multifit_linear_solve(X, y, 2.220446049250313e-16, lambda_, (rank, 0), c, rnorm, snorm, work)
    return status

def gsl_multifit_linear_applyW(X, w, y, WX, Wy):
    n = X.size1
    p = X.size2
    if n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('weight vector does not match X', 19)
        return 19
    elif n != WX.size1 or p != WX.size2:
        gsl_error('WX matrix dimensions do not match X', 19)
        return 19
    elif n != Wy.size:
        gsl_error('Wy vector must be length n', 19)
        return 19
    else:
        if WX is not X:
            gsl_matrix_memcpy(WX, X)
        if Wy is not y:
            gsl_vector_memcpy(Wy, y)
        if w is not None:
            for i in range(n):
                wi = w.data[0][w.data[1] + i * w.stride]
                row = gsl_matrix_row(WX, i)
                yi = gsl_vector_ptr(Wy, i)
                if wi < 0.0:
                    wi = 0.0
                swi = _sqrt(wi)
                gsl_vector_scale(row.vector, swi)
                yi[0][yi[1]] *= swi
        return 0

def gsl_multifit_linear_wstdform1(L, X, w, y, Xs, ys, work):
    n = X.size1
    p = X.size2
    if n > work.nmax or p > work.pmax:
        gsl_error('observation matrix larger than workspace', 19)
        return 19
    elif L is not None and p != L.size:
        gsl_error('L vector does not match X', 19)
        return 19
    elif n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('weight vector does not match X', 19)
        return 19
    elif n != Xs.size1 or p != Xs.size2:
        gsl_error('Xs matrix dimensions do not match X', 19)
        return 19
    elif n != ys.size:
        gsl_error('ys vector must be length n', 19)
        return 19
    else:
        status = 0
        status = gsl_multifit_linear_applyW(X, w, y, Xs, ys)
        if status:
            return status
        if L is not None:
            for j in range(p):
                Xj = gsl_matrix_column(Xs, j)
                lj = L.data[0][L.data[1] + j * L.stride]
                if lj == 0.0:
                    gsl_error('L matrix is singular', 1)
                    return 1
                gsl_vector_scale(Xj.vector, 1.0 / lj if lj else _fdiv(1.0, lj))
        return status

def gsl_multifit_linear_stdform1(L, X, y, Xs, ys, work):
    status = gsl_multifit_linear_wstdform1(L, X, None, y, Xs, ys, work)
    return status

def gsl_multifit_linear_L_decomp(L, tau):
    m = L.size1
    p = L.size2
    if tau.size != (m if m < p else p):
        gsl_error('tau vector must be min(m,p)', 19)
        return 19
    elif m >= p:
        status = gsl_linalg_QR_decomp(L, tau)
        return status
    else:
        LTQR = gsl_matrix_view_array(L.data, p, m)
        LT = gsl_matrix_alloc(p, m)
        gsl_matrix_transpose_memcpy(LT, L)
        gsl_matrix_memcpy(LTQR.matrix, LT)
        gsl_matrix_free(LT)
        status = gsl_linalg_QR_decomp(LTQR.matrix, tau)
        return status

def gsl_multifit_linear_wstdform2(LQR, Ltau, X, w, y, Xs, ys, M, work):
    m = LQR.size1
    n = X.size1
    p = X.size2
    if n > work.nmax or p > work.pmax:
        gsl_error('observation matrix larger than workspace', 19)
        return 19
    elif p != LQR.size2:
        gsl_error('LQR and X matrices have different numbers of columns', 19)
        return 19
    elif n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('weights vector must be length n', 19)
        return 19
    elif m >= p:
        if n != Xs.size1 or p != Xs.size2:
            gsl_error('Xs matrix must be n-by-p', 19)
            return 19
        elif n != ys.size:
            gsl_error('ys vector must have length n', 19)
            return 19
        else:
            R = gsl_matrix_const_submatrix(LQR, 0, 0, p, p)
            status = gsl_multifit_linear_applyW(X, w, y, Xs, ys)
            if status:
                return status
            for i in range(n):
                v = gsl_matrix_row(Xs, i)
                gsl_blas_dtrsv(121, 112, 131, R.matrix, v.vector)
            return 0
    else:
        pm = p - m & 18446744073709551615
        npm = n - pm & 18446744073709551615
        if npm != Xs.size1 or m != Xs.size2:
            gsl_error('Xs matrix must be (n-p+m)-by-m', 19)
            return 19
        elif npm != ys.size:
            gsl_error('ys vector must be of length (n-p+m)', 19)
            return 19
        elif n != M.size1 or p != M.size2:
            gsl_error('M matrix must be n-by-p', 19)
            return 19
        else:
            A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
            b = gsl_vector_subvector(work.t, 0, n)
            LTQR = gsl_matrix_view_array(LQR.data, p, m)
            Rp = gsl_matrix_view_array(LQR.data, m, m)
            LTtau = gsl_vector_const_subvector(Ltau, 0, m)
            MQR = gsl_matrix_submatrix(M, 0, 0, n, pm)
            Mtau = gsl_matrix_subcolumn(M, p - 1 & 18446744073709551615, 0, n if n < pm else pm)
            AKo = _gsl_matrix_view()
            AKp = _gsl_matrix_view()
            HqTAKp = _gsl_matrix_view()
            v = _gsl_vector_view()
            status = gsl_multifit_linear_applyW(X, w, y, A.matrix, b.vector)
            if status:
                return status
            gsl_linalg_QR_matQ(LTQR.matrix, LTtau.vector, A.matrix)
            AKp = gsl_matrix_submatrix(A.matrix, 0, 0, n, m)
            AKo = gsl_matrix_submatrix(A.matrix, 0, m, n, pm)
            gsl_matrix_memcpy(MQR.matrix, AKo.matrix)
            gsl_linalg_QR_decomp(MQR.matrix, Mtau.vector)
            gsl_linalg_QR_QTmat(MQR.matrix, Mtau.vector, AKp.matrix)
            HqTAKp = gsl_matrix_submatrix(AKp.matrix, pm, 0, npm, m)
            gsl_matrix_memcpy(Xs, HqTAKp.matrix)
            for i in range(npm):
                x = gsl_matrix_row(Xs, i)
                gsl_blas_dtrsv(121, 111, 131, Rp.matrix, x.vector)
            v = gsl_vector_subvector(b.vector, pm, npm)
            gsl_linalg_QR_QTvec(MQR.matrix, Mtau.vector, b.vector)
            gsl_vector_memcpy(ys, v.vector)
            return 0

def gsl_multifit_linear_stdform2(LQR, Ltau, X, y, Xs, ys, M, work):
    status = gsl_multifit_linear_wstdform2(LQR, Ltau, X, None, y, Xs, ys, M, work)
    return status

def gsl_multifit_linear_genform1(L, cs, c, work):
    if L.size > work.pmax:
        gsl_error('L vector does not match workspace', 19)
        return 19
    elif L.size != cs.size:
        gsl_error('cs vector does not match L', 19)
        return 19
    elif L.size != c.size:
        gsl_error('c vector does not match L', 19)
        return 19
    else:
        gsl_vector_memcpy(c, cs)
        gsl_vector_div(c, L)
        return 0

def gsl_multifit_linear_wgenform2(LQR, Ltau, X, w, y, cs, M, c, work):
    m = LQR.size1
    n = X.size1
    p = X.size2
    if n > work.nmax or p > work.pmax:
        gsl_error('X matrix does not match workspace', 19)
        return 19
    elif p != LQR.size2:
        gsl_error('LQR matrix does not match X', 19)
        return 19
    elif p != c.size:
        gsl_error('c vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('w vector does not match X', 19)
        return 19
    elif n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif m >= p:
        if p != cs.size:
            gsl_error('cs vector must be length p', 19)
            return 19
        else:
            R = gsl_matrix_const_submatrix(LQR, 0, 0, p, p)
            gsl_vector_memcpy(c, cs)
            s = gsl_blas_dtrsv(121, 111, 131, R.matrix, c)
            return s
    elif m != cs.size:
        gsl_error('cs vector must be length m', 19)
        return 19
    elif n != M.size1 or p != M.size2:
        gsl_error('M matrix must be size n-by-p', 19)
        return 19
    else:
        pm = p - m & 18446744073709551615
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        b = gsl_vector_subvector(work.t, 0, n)
        Rp = gsl_matrix_view_array(LQR.data, m, m)
        LTQR = gsl_matrix_view_array(LQR.data, p, m)
        LTtau = gsl_vector_const_subvector(Ltau, 0, m)
        MQR = gsl_matrix_const_submatrix(M, 0, 0, n, pm)
        Mtau = gsl_matrix_const_subcolumn(M, p - 1 & 18446744073709551615, 0, n if n < pm else pm)
        To = gsl_matrix_const_submatrix(MQR.matrix, 0, 0, pm, pm)
        workp = gsl_vector_subvector(work.xt, 0, p)
        v1 = _gsl_vector_view()
        v2 = _gsl_vector_view()
        status = gsl_multifit_linear_applyW(X, w, y, A.matrix, b.vector)
        if status:
            return status
        gsl_vector_set_zero(c)
        v1 = gsl_vector_subvector(c, 0, m)
        gsl_vector_memcpy(v1.vector, cs)
        gsl_blas_dtrsv(121, 112, 131, Rp.matrix, v1.vector)
        gsl_linalg_QR_Qvec(LTQR.matrix, LTtau.vector, c)
        gsl_blas_dgemv(111, -1.0, A.matrix, c, 1.0, b.vector)
        gsl_linalg_QR_QTvec(MQR.matrix, Mtau.vector, b.vector)
        v1 = gsl_vector_subvector(b.vector, 0, pm)
        gsl_blas_dtrsv(121, 111, 131, To.matrix, v1.vector)
        gsl_vector_set_zero(workp.vector)
        v2 = gsl_vector_subvector(workp.vector, m, pm)
        gsl_vector_memcpy(v2.vector, v1.vector)
        gsl_linalg_QR_Qvec(LTQR.matrix, LTtau.vector, workp.vector)
        gsl_vector_add(c, workp.vector)
        return 0

def gsl_multifit_linear_genform2(LQR, Ltau, X, y, cs, M, c, work):
    status = gsl_multifit_linear_wgenform2(LQR, Ltau, X, None, y, cs, M, c, work)
    return status

def gsl_multifit_linear_lreg(smin, smax, reg_param):
    if smax <= 0.0:
        gsl_error('smax must be positive', 4)
        return 4
    else:
        N = reg_param.size
        smin_ratio = 3.552713678800501e-15
        new_smin = smin if smin > smax * smin_ratio else smax * smin_ratio
        gsl_vector_set(reg_param, 0, new_smin)
        ratio = _pow(smax / new_smin if new_smin else _fdiv(smax, new_smin), _fdiv(1.0, float(N) - 1.0))
        for i in range(1, N):
            rm1 = reg_param.data[0][reg_param.data[1] + (i - 1 & 18446744073709551615) * reg_param.stride]
            gsl_vector_set(reg_param, i, ratio * rm1)
        return 0

def gsl_multifit_linear_lcurve(y, reg_param, rho, eta, work):
    n = y.size
    N = rho.size
    if n != work.n:
        gsl_error('y vector does not match workspace', 19)
        return 19
    elif N < 3:
        gsl_error('at least 3 points are needed for L-curve analysis', 19)
        return 19
    elif N != eta.size:
        gsl_error('size of rho and eta vectors do not match', 19)
        return 19
    elif reg_param.size != eta.size:
        gsl_error('size of reg_param and eta vectors do not match', 19)
        return 19
    else:
        status = 0
        p = work.p
        A = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        S = gsl_vector_subvector(work.S, 0, p)
        xt = gsl_vector_subvector(work.xt, 0, p)
        workp = gsl_matrix_subcolumn(work.QSI, 0, 0, p)
        workp2 = gsl_vector_subvector(work.D, 0, p)
        smax = S.vector.data[0][S.vector.data[1] + 0 * S.vector.stride]
        smin = S.vector.data[0][S.vector.data[1] + (p - 1 & 18446744073709551615) * S.vector.stride]
        normy = gsl_blas_dnrm2(y)
        gsl_blas_dgemv(112, 1.0, A.matrix, y, 0.0, xt.vector)
        normUTy = gsl_blas_dnrm2(xt.vector)
        dr = normy * normy - normUTy * normUTy
        gsl_multifit_linear_lreg(smin, smax, reg_param)
        for i in range(N):
            lambda_ = reg_param.data[0][reg_param.data[1] + i * reg_param.stride]
            lambda_sq = lambda_ * lambda_
            for j in range(p):
                sj = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                xtj = xt.vector.data[0][xt.vector.data[1] + j * xt.vector.stride]
                f = _fdiv(sj, sj * sj + lambda_sq)
                gsl_vector_set(workp.vector, j, f * xtj)
                gsl_vector_set(workp2.vector, j, (1.0 - sj * f) * xtj)
            gsl_vector_set(eta, i, gsl_blas_dnrm2(workp.vector))
            gsl_vector_set(rho, i, gsl_blas_dnrm2(workp2.vector))
        if n > p and dr > 0.0:
            for i in range(N):
                rhoi = rho.data[0][rho.data[1] + i * rho.stride]
                ptr = gsl_vector_ptr(rho, i)
                ptr[0][ptr[1]] = _sqrt(rhoi * rhoi + dr)
        gsl_vector_set_all(work.D, 1.0)
        return status

def gsl_multifit_linear_lcurvature(y, reg_param, rho, eta, kappa, work):
    n = y.size
    N = rho.size
    if n != work.n:
        gsl_error('y vector does not match workspace', 19)
        return 19
    elif N != eta.size:
        gsl_error('size of rho and eta vectors do not match', 19)
        return 19
    elif reg_param.size != N:
        gsl_error('size of reg_param and rho vectors do not match', 19)
        return 19
    elif kappa.size != N:
        gsl_error('size of reg_param and rho vectors do not match', 19)
        return 19
    else:
        status = 0
        p = work.p
        U = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        S = gsl_vector_subvector(work.S, 0, p)
        beta = gsl_vector_subvector(work.xt, 0, p)
        gsl_blas_dgemv(112, 1.0, U.matrix, y, 0.0, beta.vector)
        for i in range(N):
            lambda_ = reg_param.data[0][reg_param.data[1] + i * reg_param.stride]
            lambda_sq = lambda_ * lambda_
            eta_i = eta.data[0][eta.data[1] + i * eta.stride]
            rho_i = rho.data[0][rho.data[1] + i * rho.stride]
            phi_i = 0.0
            dphi_i = 0.0
            psi_i = 0.0
            dpsi_i = 0.0
            for j in range(p):
                beta_j = beta.vector.data[0][beta.vector.data[1] + j * beta.vector.stride]
                s_j = S.vector.data[0][S.vector.data[1] + j * S.vector.stride]
                sj_sq = s_j * s_j
                f_j = _fdiv(sj_sq, sj_sq + lambda_sq)
                onemf_j = 1.0 - f_j
                f1_j = -2.0 * f_j * onemf_j / lambda_ if lambda_ else _fdiv(-2.0 * f_j * onemf_j, lambda_)
                f2_j = -f1_j * (3.0 - 4.0 * f_j) / lambda_ if lambda_ else _fdiv(-f1_j * (3.0 - 4.0 * f_j), lambda_)
                xi_j = beta_j / s_j if s_j else _fdiv(beta_j, s_j)
                phi_i += f_j * f1_j * xi_j * xi_j
                psi_i += onemf_j * f1_j * beta_j * beta_j
                dphi_i += (f1_j * f1_j + f_j * f2_j) * xi_j * xi_j
                dpsi_i += (-f1_j * f1_j + onemf_j * f2_j) * beta_j * beta_j
            deta_i = phi_i / eta_i if eta_i else _fdiv(phi_i, eta_i)
            drho_i = -psi_i / rho_i if rho_i else _fdiv(-psi_i, rho_i)
            ddeta_i = (dphi_i / eta_i if eta_i else _fdiv(dphi_i, eta_i)) - deta_i * (deta_i / eta_i if eta_i else _fdiv(deta_i, eta_i))
            ddrho_i = (-dpsi_i / rho_i if rho_i else _fdiv(-dpsi_i, rho_i)) - drho_i * (drho_i / rho_i if rho_i else _fdiv(drho_i, rho_i))
            dlogeta_i = deta_i / eta_i if eta_i else _fdiv(deta_i, eta_i)
            dlogrho_i = drho_i / rho_i if rho_i else _fdiv(drho_i, rho_i)
            ddlogeta_i = (ddeta_i / eta_i if eta_i else _fdiv(ddeta_i, eta_i)) - dlogeta_i * dlogeta_i
            ddlogrho_i = (ddrho_i / rho_i if rho_i else _fdiv(ddrho_i, rho_i)) - dlogrho_i * dlogrho_i
            kappa_i = _fdiv(dlogrho_i * ddlogeta_i - ddlogrho_i * dlogeta_i, _pow(dlogrho_i * dlogrho_i + dlogeta_i * dlogeta_i, 1.5))
            gsl_vector_set(kappa, i, kappa_i)
        return status

def gsl_multifit_linear_lcurvature_menger(rho, eta, kappa):
    n = rho.size
    if n < 3:
        gsl_error('at least 3 points are needed for Menger curvature', 19)
        return 19
    elif n != eta.size:
        gsl_error('size of rho and eta vectors do not match', 19)
        return 19
    elif n != kappa.size:
        gsl_error('size of rho and kappa vectors do not match', 19)
        return 19
    else:
        x1 = _log(rho.data[0][rho.data[1] + 0 * rho.stride])
        y1 = _log(eta.data[0][eta.data[1] + 0 * eta.stride])
        x2 = _log(rho.data[0][rho.data[1] + 1 * rho.stride])
        y2 = _log(eta.data[0][eta.data[1] + 1 * eta.stride])
        for i in range(1, n - 1 & 18446744073709551615):
            x3 = _log(rho.data[0][rho.data[1] + (i + 1) * rho.stride])
            y3 = _log(eta.data[0][eta.data[1] + (i + 1) * eta.stride])
            a = gsl_hypot(x1 - x2, y1 - y2)
            b = gsl_hypot(x2 - x3, y2 - y3)
            c = gsl_hypot(x1 - x3, y1 - y3)
            kappa_i = [0.0]
            menger(a, b, c, (kappa_i, 0))
            gsl_vector_set(kappa, i, kappa_i[0])
            x1 = x2
            y1 = y2
            x2 = x3
            y2 = y3
        gsl_vector_set(kappa, 0, kappa.data[0][kappa.data[1] + 1 * kappa.stride])
        gsl_vector_set(kappa, n - 1 & 18446744073709551615, kappa.data[0][kappa.data[1] + (n - 2 & 18446744073709551615) * kappa.stride])
        return 0

def gsl_multifit_linear_lcorner(rho, eta, idx):
    n = rho.size
    if n < 3:
        gsl_error('at least 3 points are needed for L-curve analysis', 19)
        return 19
    elif n != eta.size:
        gsl_error('size of rho and eta vectors do not match', 19)
        return 19
    else:
        s = 0
        kappa_max = -1.0
        x1 = _log(rho.data[0][rho.data[1] + 0 * rho.stride])
        y1 = _log(eta.data[0][eta.data[1] + 0 * eta.stride])
        x2 = _log(rho.data[0][rho.data[1] + 1 * rho.stride])
        y2 = _log(eta.data[0][eta.data[1] + 1 * eta.stride])
        for i in range(1, n - 1 & 18446744073709551615):
            x3 = _log(rho.data[0][rho.data[1] + (i + 1) * rho.stride])
            y3 = _log(eta.data[0][eta.data[1] + (i + 1) * eta.stride])
            a = gsl_hypot(x1 - x2, y1 - y2)
            b = gsl_hypot(x2 - x3, y2 - y3)
            c = gsl_hypot(x1 - x3, y1 - y3)
            kappa_i = [0.0]
            s = menger(a, b, c, (kappa_i, 0))
            if s:
                continue
            if kappa_max < kappa_i[0]:
                kappa_max = kappa_i[0]
                idx[0][idx[1]] = i
            x1 = x2
            y1 = y2
            x2 = x3
            y2 = y3
        if kappa_max <= 0.0:
            gsl_error('failed to find maximum curvature', 4)
            return 4
        return s

def gsl_multifit_linear_lcorner2(reg_param, eta, idx):
    n = reg_param.size
    if n < 3:
        gsl_error('at least 3 points are needed for L-curve analysis', 19)
        return 19
    elif n != eta.size:
        gsl_error('size of reg_param and eta vectors do not match', 19)
        return 19
    else:
        s = 0
        rmin = -1.0
        x1 = reg_param.data[0][reg_param.data[1] + 0 * reg_param.stride]
        x1 *= x1
        y1 = eta.data[0][eta.data[1] + 0 * eta.stride]
        y1 *= y1
        x2 = reg_param.data[0][reg_param.data[1] + 1 * reg_param.stride]
        x2 *= x2
        y2 = eta.data[0][eta.data[1] + 1 * eta.stride]
        y2 *= y2
        for i in range(1, n - 1 & 18446744073709551615):
            lamip1 = reg_param.data[0][reg_param.data[1] + (i + 1) * reg_param.stride]
            etaip1 = eta.data[0][eta.data[1] + (i + 1) * eta.stride]
            x3 = lamip1 * lamip1
            y3 = etaip1 * etaip1
            x21 = x2 - x1
            y21 = y2 - y1
            x31 = x3 - x1
            y31 = y3 - y1
            h21 = x21 * x21 + y21 * y21
            h31 = x31 * x31 + y31 * y31
            d = abs(2.0 * (x21 * y31 - x31 * y21))
            r = _sqrt(h21 * h31 * ((x3 - x2) * (x3 - x2) + (y3 - y2) * (y3 - y2))) / d if d else _fdiv(_sqrt(h21 * h31 * ((x3 - x2) * (x3 - x2) + (y3 - y2) * (y3 - y2))), d)
            if gsl_finite(r):
                if r < rmin or rmin < 0.0:
                    rmin = r
                    idx[0][idx[1]] = i
            x1 = x2
            y1 = y2
            x2 = x3
            y2 = y3
        if rmin < 0.0:
            gsl_error('failed to find minimum radius', 4)
            return 4
        return s

def gsl_multifit_linear_Lk(p, k, L):
    if p <= k:
        gsl_error('p must be larger than derivative order', 19)
        return 19
    elif k >= 99:
        gsl_error('derivative order k too large', 19)
        return 19
    elif p - k & 18446744073709551615 != L.size1 or p != L.size2:
        gsl_error('L matrix must be (p-k)-by-p', 19)
        return 19
    else:
        c_data = [0.0] * 100
        cv = gsl_vector_view_array((c_data, 0), k + 1)
        if k == 0:
            gsl_matrix_set_identity(L)
            return 0
        gsl_matrix_set_zero(L)
        gsl_vector_set_zero(cv.vector)
        gsl_vector_set(cv.vector, 0, -1.0)
        gsl_vector_set(cv.vector, 1, 1.0)
        for i in range(1, k):
            cjm1 = 0.0
            for j in range(k + 1):
                cj = cv.vector.data[0][cv.vector.data[1] + j * cv.vector.stride]
                gsl_vector_set(cv.vector, j, cjm1 - cj)
                cjm1 = cj
        for i in range(k + 1):
            v = gsl_matrix_superdiagonal(L, i)
            ci = cv.vector.data[0][cv.vector.data[1] + i * cv.vector.stride]
            gsl_vector_set_all(v.vector, ci)
        return 0

def gsl_multifit_linear_Lsobolev(p, kmax, alpha, L, work):
    if p > work.pmax:
        gsl_error('p is larger than workspace', 19)
        return 19
    elif p <= kmax:
        gsl_error('p must be larger than derivative order', 19)
        return 19
    elif kmax + 1 != alpha.size:
        gsl_error('alpha must be size kmax + 1', 19)
        return 19
    elif p != L.size1:
        gsl_error('L matrix is wrong size', 19)
        return 19
    elif L.size1 != L.size2:
        gsl_error('L matrix is not square', 20)
        return 20
    else:
        d = gsl_matrix_diagonal(L)
        alpha0 = alpha.data[0][alpha.data[1] + 0 * alpha.stride]
        gsl_matrix_set_zero(L)
        gsl_vector_add_constant(d.vector, alpha0 * alpha0)
        for k in range(1, kmax + 1):
            Lk = gsl_matrix_submatrix(work.Q, 0, 0, p - k & 18446744073709551615, p)
            ak = alpha.data[0][alpha.data[1] + k * alpha.stride]
            s = gsl_multifit_linear_Lk(p, k, Lk.matrix)
            if s:
                return s
            gsl_matrix_scale(Lk.matrix, ak)
            gsl_blas_dsyrk(122, 112, 1.0, Lk.matrix, 1.0, L)
        s = gsl_linalg_cholesky_decomp1(L)
        if s:
            return s
        gsl_matrix_transpose_tricpy(122, 132, L, L)
        for j in range(p):
            for k in range(j):
                gsl_matrix_set(L, j, k, 0.0)
        return 0

def menger(a, b, c, kappa):
    if (a <= 0.0 or b <= 0.0) or c <= 0.0:
        kappa[0][kappa[1]] = 0.0
        return 1
    elif (b + c < a or c + a < b) or a + b < c:
        kappa[0][kappa[1]] = 0.0
        return 1
    else:
        if a < b:
            if a < c:
                min_ = a
                if b < c:
                    middle = b
                    max_ = c
                else:
                    middle = c
                    max_ = b
            else:
                min_ = c
                middle = a
                max_ = b
        elif b < c:
            min_ = b
            if a < c:
                middle = a
                max_ = c
            else:
                middle = c
                max_ = a
        else:
            min_ = c
            middle = b
            max_ = a
        if min_ + middle == max_:
            kappa[0][kappa[1]] = 0.0
            return 0
        A = _sqrt((max_ + (middle + min_)) * (min_ - (max_ - middle)) * (min_ + (max_ - middle)) * (max_ + (middle - min_)))
        kappa[0][kappa[1]] = _fdiv(A, a * b * c)
        return 0
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dsyrk, gsl_blas_dtrsv
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..sys.hypot import gsl_hypot
from ..linalg.qr import gsl_linalg_QR_QTmat, gsl_linalg_QR_QTvec, gsl_linalg_QR_Qvec, gsl_linalg_QR_decomp, gsl_linalg_QR_matQ
from ..linalg.cholesky import gsl_linalg_cholesky_decomp1
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_identity, gsl_matrix_set_zero
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_subcolumn, gsl_matrix_diagonal, gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_superdiagonal
from ..matrix.submatrix import gsl_matrix_const_submatrix, gsl_matrix_submatrix
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.oper import gsl_matrix_scale
from ..matrix.matrix import gsl_matrix_set
from ..matrix.swap import gsl_matrix_transpose_memcpy, gsl_matrix_transpose_tricpy
from ..matrix.view import gsl_matrix_view_array
from ..vector.oper import gsl_vector_add, gsl_vector_add_constant, gsl_vector_div, gsl_vector_scale
from ..vector.subvector import gsl_vector_const_subvector, gsl_vector_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all, gsl_vector_set_zero
from ..vector.view import gsl_vector_view_array
