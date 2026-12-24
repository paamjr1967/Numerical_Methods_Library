"""Translated from multifit/lmder.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multifit_fdfsolver_type

class lmder_state_t(_Struct):
    __slots__ = ('iter', 'xnorm', 'fnorm', 'delta', 'par', 'J', 'r', 'tau', 'diag', 'qtf', 'newton', 'gradient', 'x_trial', 'f_trial', 'df', 'sdiag', 'rptdx', 'weights', 'w', 'work1', 'perm')

    def __init__(self, iter=0, xnorm=0.0, fnorm=0.0, delta=0.0, par=0.0, J=None, r=None, tau=None, diag=None, qtf=None, newton=None, gradient=None, x_trial=None, f_trial=None, df=None, sdiag=None, rptdx=None, weights=None, w=None, work1=None, perm=None):
        self.iter = iter
        self.xnorm = xnorm
        self.fnorm = fnorm
        self.delta = delta
        self.par = par
        self.J = J
        self.r = r
        self.tau = tau
        self.diag = diag
        self.qtf = qtf
        self.newton = newton
        self.gradient = gradient
        self.x_trial = x_trial
        self.f_trial = f_trial
        self.df = df
        self.sdiag = sdiag
        self.rptdx = rptdx
        self.weights = weights
        self.w = w
        self.work1 = work1
        self.perm = perm

    def copy(self):
        return lmder_state_t(self.iter, self.xnorm, self.fnorm, self.delta, self.par, self.J, self.r, self.tau, self.diag, self.qtf, self.newton, self.gradient, self.x_trial, self.f_trial, self.df, self.sdiag, self.rptdx, self.weights, self.w, self.work1, self.perm)

def enorm(f):
    return gsl_blas_dnrm2(f)

def scaled_enorm(d, f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        di = d.data[0][d.data[1] + i * d.stride]
        u = di * fi
        e2 += u * u
    return _sqrt(e2)

def compute_delta(diag, x):
    Dx = scaled_enorm(diag, x)
    factor = 100.0
    return factor * Dx if Dx > 0.0 else factor

def compute_actual_reduction(fnorm, fnorm1):
    if 0.1 * fnorm1 < fnorm:
        u = fnorm1 / fnorm if fnorm else _fdiv(fnorm1, fnorm)
        actred = 1.0 - u * u
    else:
        actred = -1.0
    return actred

def compute_diag(J, diag):
    p = J.size2
    for j in range(p):
        v = gsl_matrix_const_column(J, j)
        norm = gsl_blas_dnrm2(v.vector)
        if norm == 0.0:
            norm = 1.0
        gsl_vector_set(diag, j, norm)

def update_diag(J, diag):
    p = J.size2
    for j in range(p):
        v = gsl_matrix_const_column(J, j)
        norm = gsl_blas_dnrm2(v.vector)
        diagj = gsl_vector_ptr(diag, j)
        if norm == 0.0:
            norm = 1.0
        diagj[0][diagj[1]] = diagj[0][diagj[1]] if diagj[0][diagj[1]] > norm else norm

def compute_rptdx(r, p, dx, rptdx):
    N = dx.size
    for i in range(N):
        sum = 0.0
        for j in range(i, N):
            pj = p.data[0][p.data[1] + j]
            sum += r.data[0][r.data[1] + i * r.tda + j] * dx.data[0][dx.data[1] + pj * dx.stride]
        gsl_vector_set(rptdx, i, sum)

def compute_trial_step(x, dx, x_trial):
    N = x.size
    for i in range(N):
        pi = dx.data[0][dx.data[1] + i * dx.stride]
        xi = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(x_trial, i, xi + pi)

def qrsolv(r, p, lambda_, diag, qtb, x, sdiag, wa):
    n = r.size2
    for j in range(n):
        rjj = r.data[0][r.data[1] + j * r.tda + j]
        qtbj = qtb.data[0][qtb.data[1] + j * qtb.stride]
        for i in range(j + 1, n):
            rji = r.data[0][r.data[1] + j * r.tda + i]
            gsl_matrix_set(r, i, j, rji)
        gsl_vector_set(x, j, rjj)
        gsl_vector_set(wa, j, qtbj)
    else:
        j = max(0, n)
    for j in range(n):
        pj = p.data[0][p.data[1] + j]
        diagpj = lambda_ * diag.data[0][diag.data[1] + pj * diag.stride]
        if diagpj == 0.0:
            continue
        gsl_vector_set(sdiag, j, diagpj)
        for k in range(j + 1, n):
            gsl_vector_set(sdiag, k, 0.0)
        qtbpj = 0.0
        for k in range(j, n):
            wak = wa.data[0][wa.data[1] + k * wa.stride]
            rkk = r.data[0][r.data[1] + k * r.tda + k]
            sdiagk = sdiag.data[0][sdiag.data[1] + k * sdiag.stride]
            if sdiagk == 0.0:
                continue
            if abs(rkk) < abs(sdiagk):
                cotangent = rkk / sdiagk if sdiagk else _fdiv(rkk, sdiagk)
                sine = _fdiv(0.5, _sqrt(0.25 + 0.25 * cotangent * cotangent))
                cosine = sine * cotangent
            else:
                tangent = sdiagk / rkk if rkk else _fdiv(sdiagk, rkk)
                cosine = _fdiv(0.5, _sqrt(0.25 + 0.25 * tangent * tangent))
                sine = cosine * tangent
            new_rkk = cosine * rkk + sine * sdiagk
            new_wak = cosine * wak + sine * qtbpj
            qtbpj = -sine * wak + cosine * qtbpj
            gsl_matrix_set(r, k, k, new_rkk)
            gsl_vector_set(wa, k, new_wak)
            for i in range(k + 1, n):
                rik = r.data[0][r.data[1] + i * r.tda + k]
                sdiagi = sdiag.data[0][sdiag.data[1] + i * sdiag.stride]
                new_rik = cosine * rik + sine * sdiagi
                new_sdiagi = -sine * rik + cosine * sdiagi
                gsl_matrix_set(r, i, k, new_rik)
                gsl_vector_set(sdiag, i, new_sdiagi)
        rjj = r.data[0][r.data[1] + j * r.tda + j]
        xj = x.data[0][x.data[1] + j * x.stride]
        gsl_vector_set(sdiag, j, rjj)
        gsl_matrix_set(r, j, j, xj)
    else:
        j = max(0, n)
    nsing = n
    for j in range(n):
        sdiagj = sdiag.data[0][sdiag.data[1] + j * sdiag.stride]
        if sdiagj == 0.0:
            nsing = j
            break
    else:
        j = max(0, n)
    for j in range(nsing, n):
        gsl_vector_set(wa, j, 0.0)
    else:
        j = max(nsing, n)
    for k in range(nsing):
        sum = 0.0
        j = nsing - 1 - k & 18446744073709551615
        for i in range(j + 1, nsing):
            sum += r.data[0][r.data[1] + i * r.tda + j] * wa.data[0][wa.data[1] + i * wa.stride]
        waj = wa.data[0][wa.data[1] + j * wa.stride]
        sdiagj = sdiag.data[0][sdiag.data[1] + j * sdiag.stride]
        gsl_vector_set(wa, j, (waj - sum) / sdiagj if sdiagj else _fdiv(waj - sum, sdiagj))
    for j in range(n):
        pj = p.data[0][p.data[1] + j]
        waj = wa.data[0][wa.data[1] + j * wa.stride]
        gsl_vector_set(x, pj, waj)
    else:
        j = max(0, n)
    return 0

def count_nsing(r):
    n = r.size2
    for i in range(n):
        rii = r.data[0][r.data[1] + i * r.tda + i]
        if rii == 0.0:
            break
    else:
        i = max(0, n)
    return i

def compute_newton_direction(r, perm, qtf, x):
    n = r.size2
    for i in range(n):
        qtfi = qtf.data[0][qtf.data[1] + i * qtf.stride]
        gsl_vector_set(x, i, qtfi)
    nsing = count_nsing(r)
    for i in range(nsing, n):
        gsl_vector_set(x, i, 0.0)
    if nsing > 0:
        for j in range(nsing - 1, -1, -1):
            rjj = r.data[0][r.data[1] + j * r.tda + j]
            temp = x.data[0][x.data[1] + j * x.stride] / rjj if rjj else _fdiv(x.data[0][x.data[1] + j * x.stride], rjj)
            gsl_vector_set(x, j, temp)
            for i in range(j):
                rij = r.data[0][r.data[1] + i * r.tda + j]
                xi = x.data[0][x.data[1] + i * x.stride]
                gsl_vector_set(x, i, xi - rij * temp)
    gsl_permute_vector_inverse(perm, x)

def compute_newton_correction(r, sdiag, p, x, dxnorm, diag, w):
    n = r.size2
    for i in range(n):
        pi = p.data[0][p.data[1] + i]
        dpi = diag.data[0][diag.data[1] + pi * diag.stride]
        xpi = x.data[0][x.data[1] + pi * x.stride]
        gsl_vector_set(w, i, dpi * (dpi * xpi) / dxnorm if dxnorm else _fdiv(dpi * (dpi * xpi), dxnorm))
    for j in range(n):
        sj = sdiag.data[0][sdiag.data[1] + j * sdiag.stride]
        wj = w.data[0][w.data[1] + j * w.stride]
        tj = wj / sj if sj else _fdiv(wj, sj)
        gsl_vector_set(w, j, tj)
        for i in range(j + 1, n):
            rij = r.data[0][r.data[1] + i * r.tda + j]
            wi = w.data[0][w.data[1] + i * w.stride]
            gsl_vector_set(w, i, wi - rij * tj)

def compute_newton_bound(r, x, dxnorm, perm, diag, w):
    n = r.size2
    nsing = count_nsing(r)
    if nsing < n:
        gsl_vector_set_zero(w)
        return
    for i in range(n):
        pi = perm.data[0][perm.data[1] + i]
        dpi = diag.data[0][diag.data[1] + pi * diag.stride]
        xpi = x.data[0][x.data[1] + pi * x.stride]
        gsl_vector_set(w, i, dpi * (dpi * xpi / dxnorm if dxnorm else _fdiv(dpi * xpi, dxnorm)))
    for j in range(n):
        sum = 0.0
        for i in range(j):
            sum += r.data[0][r.data[1] + i * r.tda + j] * w.data[0][w.data[1] + i * w.stride]
        rjj = r.data[0][r.data[1] + j * r.tda + j]
        wj = w.data[0][w.data[1] + j * w.stride]
        gsl_vector_set(w, j, (wj - sum) / rjj if rjj else _fdiv(wj - sum, rjj))

def compute_gradient_direction(r, p, qtf, diag, g):
    n = r.size2
    for j in range(n):
        sum = 0.0
        for i in range(j + 1):
            sum += r.data[0][r.data[1] + i * r.tda + j] * qtf.data[0][qtf.data[1] + i * qtf.stride]
        pj = p.data[0][p.data[1] + j]
        dpj = diag.data[0][diag.data[1] + pj * diag.stride]
        gsl_vector_set(g, j, sum / dpj if dpj else _fdiv(sum, dpj))

def compute_gradient(r, qtf, g):
    n = r.size2
    for j in range(n):
        sum = 0.0
        for i in range(j + 1):
            sum += r.data[0][r.data[1] + i * r.tda + j] * qtf.data[0][qtf.data[1] + i * qtf.stride]
        gsl_vector_set(g, j, sum)

class _Goto_iteration(Exception):
    pass

class _Goto_line220(Exception):
    pass

def lmpar(r, perm, qtf, diag, delta, par_inout, newton, gradient, sdiag, x, w):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                par = par_inout[0][par_inout[1]]
                iter = 0
                compute_newton_direction(r, perm, qtf, newton)
                dxnorm = scaled_enorm(diag, newton)
                fp = dxnorm - delta
                if fp <= 0.1 * delta:
                    gsl_vector_memcpy(x, newton)
                    par_inout[0][par_inout[1]] = 0.0
                    return 0
                compute_newton_bound(r, newton, dxnorm, perm, diag, w)
                wnorm = enorm(w)
                phider = wnorm * wnorm
                if wnorm > 0.0:
                    par_lower = _fdiv(fp, delta * phider)
                else:
                    par_lower = 0.0
                compute_gradient_direction(r, perm, qtf, diag, gradient)
                gnorm = enorm(gradient)
                par_upper = gnorm / delta if delta else _fdiv(gnorm, delta)
                if par_upper == 0.0:
                    par_upper = _fdiv(2.2250738585072014e-308, delta if delta < 0.1 else 0.1)
                if par > par_upper:
                    par = par_upper
                elif par < par_lower:
                    par = par_lower
                if par == 0.0:
                    par = gnorm / dxnorm if dxnorm else _fdiv(gnorm, dxnorm)
            if _pc1 <= 1:
                iter += 1
                if par == 0.0:
                    par = 0.001 * par_upper if 0.001 * par_upper > 2.2250738585072014e-308 else 2.2250738585072014e-308
                sqrt_par = _sqrt(par)
                qrsolv(r, perm, sqrt_par, diag, qtf, x, sdiag, w)
                dxnorm = scaled_enorm(diag, x)
                fp_old = fp
                fp = dxnorm - delta
                if abs(fp) <= 0.1 * delta:
                    raise _Goto_line220
                if (par_lower == 0.0 and fp <= fp_old) and fp_old < 0.0:
                    raise _Goto_line220
                if iter == 10:
                    raise _Goto_line220
                compute_newton_correction(r, sdiag, perm, x, dxnorm, diag, w)
                wnorm = enorm(w)
                par_c = _fdiv(fp, delta * wnorm * wnorm)
                if fp > 0.0:
                    if par > par_lower:
                        par_lower = par
                elif fp < 0.0:
                    if par < par_upper:
                        par_upper = par
                par = par_lower if par_lower > par + par_c else par + par_c
                raise _Goto_iteration
            if _pc1 <= 2:
                par_inout[0][par_inout[1]] = par
                return 0
            break
        except _Goto_iteration:
            _pc1 = 1
        except _Goto_line220:
            _pc1 = 2

def set_(vstate, swts, fdf, x, f, dx, scale):
    state = _ps(vstate, lmder_state_t)
    r = state.r
    tau = state.tau
    qtf = state.qtf
    diag = state.diag
    work1 = state.work1
    perm = state.perm
    signum = [0]
    fdf.nevalf = 0
    fdf.nevaldf = 0
    status = gsl_multifit_eval_wf(fdf, x, swts, f)
    if status:
        return status
    if fdf.df is not None:
        status = gsl_multifit_eval_wdf(fdf, x, swts, r)
    else:
        status = gsl_multifit_fdfsolver_dif_df(x, swts, fdf, f, r)
    gsl_matrix_memcpy(state.J, r)
    if status:
        return status
    state.par = 0.0
    state.iter = 1
    state.fnorm = enorm(f)
    gsl_vector_set_all(dx, 0.0)
    if scale:
        compute_diag(r, diag)
    else:
        gsl_vector_set_all(diag, 1.0)
    state.xnorm = scaled_enorm(diag, x)
    state.delta = compute_delta(diag, x)
    gsl_linalg_QRPT_decomp(r, tau, perm, (signum, 0), work1)
    gsl_vector_memcpy(qtf, f)
    gsl_linalg_QR_QTvec(r, tau, qtf)
    gsl_vector_set_zero(state.rptdx)
    gsl_vector_set_zero(state.w)
    gsl_vector_set_zero(state.f_trial)
    return 0

class _Goto_lm_iteration(Exception):
    pass

def iterate(vstate, swts, fdf, x, f, dx, scale):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                state = _ps(vstate, lmder_state_t)
                r = state.r
                tau = state.tau
                diag = state.diag
                qtf = state.qtf
                x_trial = state.x_trial
                f_trial = state.f_trial
                rptdx = state.rptdx
                newton = state.newton
                gradient = state.gradient
                sdiag = state.sdiag
                w = state.w
                work1 = state.work1
                perm = state.perm
                iter = 0
                p1 = 0.1
                p25 = 0.25
                p5 = 0.5
                p75 = 0.75
                p0001 = 0.0001
                if state.fnorm == 0.0:
                    return 0
                compute_gradient_direction(r, perm, qtf, diag, gradient)
                iamax = gsl_blas_idamax(gradient)
                gnorm = abs(gradient.data[0][gradient.data[1] + iamax * gradient.stride] / state.fnorm if state.fnorm else _fdiv(gradient.data[0][gradient.data[1] + iamax * gradient.stride], state.fnorm))
            if _pc1 <= 1:
                iter += 1
                status = lmpar(r, perm, qtf, diag, state.delta, (_Field(state, 'par'), 0), newton, gradient, sdiag, dx, w)
                if status:
                    return status
                gsl_vector_scale(dx, -1.0)
                compute_trial_step(x, dx, state.x_trial)
                pnorm = scaled_enorm(diag, dx)
                if state.iter == 1:
                    if pnorm < state.delta:
                        state.delta = pnorm
                status = gsl_multifit_eval_wf(fdf, x_trial, swts, f_trial)
                if status:
                    return status
                fnorm1 = enorm(f_trial)
                actred = compute_actual_reduction(state.fnorm, fnorm1)
                compute_rptdx(r, perm, dx, rptdx)
                fnorm1p = enorm(rptdx)
                t1 = fnorm1p / state.fnorm if state.fnorm else _fdiv(fnorm1p, state.fnorm)
                t2 = _sqrt(state.par) * pnorm / state.fnorm if state.fnorm else _fdiv(_sqrt(state.par) * pnorm, state.fnorm)
                prered = t1 * t1 + (t2 * t2 / p5 if p5 else _fdiv(t2 * t2, p5))
                dirder = -(t1 * t1 + t2 * t2)
                if prered > 0.0:
                    ratio = actred / prered if prered else _fdiv(actred, prered)
                else:
                    ratio = 0.0
                if ratio > p25:
                    if state.par == 0.0 or ratio >= p75:
                        state.delta = pnorm / p5 if p5 else _fdiv(pnorm, p5)
                        state.par *= p5
                else:
                    temp = p5 if actred >= 0.0 else _fdiv(p5 * dirder, dirder + p5 * actred)
                    if p1 * fnorm1 >= state.fnorm or temp < p1:
                        temp = p1
                    state.delta = temp * (state.delta if state.delta < (pnorm / p1 if p1 else _fdiv(pnorm, p1)) else pnorm / p1 if p1 else _fdiv(pnorm, p1))
                    state.par = state.par / temp if temp else _fdiv(state.par, temp)
                if ratio >= p0001:
                    gsl_vector_memcpy(x, x_trial)
                    gsl_vector_memcpy(f, f_trial)
                    if fdf.df is not None:
                        status = gsl_multifit_eval_wdf(fdf, x_trial, swts, r)
                    else:
                        status = gsl_multifit_fdfsolver_dif_df(x_trial, swts, fdf, f_trial, r)
                    if status:
                        return status
                    state.xnorm = scaled_enorm(diag, x)
                    state.fnorm = fnorm1
                    state.iter += 1
                    if scale:
                        update_diag(r, diag)
                    signum = [0]
                    gsl_matrix_memcpy(state.J, r)
                    gsl_linalg_QRPT_decomp(r, tau, perm, (signum, 0), work1)
                    gsl_vector_memcpy(qtf, f)
                    gsl_linalg_QR_QTvec(r, tau, qtf)
                    return 0
                elif (abs(actred) <= 2.220446049250313e-16 and prered <= 2.220446049250313e-16) and p5 * ratio <= 1.0:
                    return 29
                elif state.delta <= 2.220446049250313e-16 * state.xnorm:
                    return 30
                elif gnorm <= 2.220446049250313e-16:
                    return 31
                elif iter < 10:
                    raise _Goto_lm_iteration
                return 27
            break
        except _Goto_lm_iteration:
            _pc1 = 1

def lmder_alloc(vstate, n, p):
    state = _ps(vstate, lmder_state_t)
    J = gsl_matrix_alloc(n, p)
    if J is None:
        gsl_error('failed to allocate space for J', 8)
        return 8
    state.J = J
    r = gsl_matrix_alloc(n, p)
    if r is None:
        gsl_error('failed to allocate space for r', 8)
        return 8
    state.r = r
    tau = gsl_vector_calloc(n if n < p else p)
    if tau is None:
        gsl_matrix_free(r)
        gsl_error('failed to allocate space for tau', 8)
        return 8
    state.tau = tau
    diag = gsl_vector_calloc(p)
    if diag is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_error('failed to allocate space for diag', 8)
        return 8
    state.diag = diag
    qtf = gsl_vector_calloc(n)
    if qtf is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_error('failed to allocate space for qtf', 8)
        return 8
    state.qtf = qtf
    newton = gsl_vector_calloc(p)
    if newton is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_error('failed to allocate space for newton', 8)
        return 8
    state.newton = newton
    gradient = gsl_vector_calloc(p)
    if gradient is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_error('failed to allocate space for gradient', 8)
        return 8
    state.gradient = gradient
    x_trial = gsl_vector_calloc(p)
    if x_trial is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_error('failed to allocate space for x_trial', 8)
        return 8
    state.x_trial = x_trial
    f_trial = gsl_vector_calloc(n)
    if f_trial is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_error('failed to allocate space for f_trial', 8)
        return 8
    state.f_trial = f_trial
    df = gsl_vector_calloc(n)
    if df is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_error('failed to allocate space for df', 8)
        return 8
    state.df = df
    sdiag = gsl_vector_calloc(p)
    if sdiag is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_error('failed to allocate space for sdiag', 8)
        return 8
    state.sdiag = sdiag
    rptdx = gsl_vector_calloc(n)
    if rptdx is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(sdiag)
        gsl_error('failed to allocate space for rptdx', 8)
        return 8
    state.rptdx = rptdx
    w = gsl_vector_calloc(n)
    if w is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(sdiag)
        gsl_vector_free(rptdx)
        gsl_error('failed to allocate space for w', 8)
        return 8
    state.w = w
    work1 = gsl_vector_calloc(p)
    if work1 is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(sdiag)
        gsl_vector_free(rptdx)
        gsl_vector_free(w)
        gsl_error('failed to allocate space for work1', 8)
        return 8
    state.work1 = work1
    perm = gsl_permutation_calloc(p)
    if perm is None:
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(sdiag)
        gsl_vector_free(rptdx)
        gsl_vector_free(w)
        gsl_vector_free(work1)
        gsl_error('failed to allocate space for perm', 8)
        return 8
    state.perm = perm
    return 0

def lmder_set(vstate, swts, fdf, x, f, dx):
    status = set_(vstate, swts, fdf, x, f, dx, 0)
    return status

def lmsder_set(vstate, swts, fdf, x, f, dx):
    status = set_(vstate, swts, fdf, x, f, dx, 1)
    return status

def lmder_iterate(vstate, swts, fdf, x, f, dx):
    status = iterate(vstate, swts, fdf, x, f, dx, 0)
    return status

def lmsder_iterate(vstate, swts, fdf, x, f, dx):
    status = iterate(vstate, swts, fdf, x, f, dx, 1)
    return status

def lmder_gradient(vstate, g):
    state = _ps(vstate, lmder_state_t)
    compute_gradient(state.r, state.qtf, g)
    return 0

def lmder_jac(vstate, J):
    state = _ps(vstate, lmder_state_t)
    s = gsl_matrix_memcpy(J, state.J)
    return s

def lmder_free(vstate):
    state = _ps(vstate, lmder_state_t)
    if state.perm is not None:
        gsl_permutation_free(state.perm)
    if state.work1 is not None:
        gsl_vector_free(state.work1)
    if state.w is not None:
        gsl_vector_free(state.w)
    if state.rptdx is not None:
        gsl_vector_free(state.rptdx)
    if state.sdiag is not None:
        gsl_vector_free(state.sdiag)
    if state.df is not None:
        gsl_vector_free(state.df)
    if state.f_trial is not None:
        gsl_vector_free(state.f_trial)
    if state.x_trial is not None:
        gsl_vector_free(state.x_trial)
    if state.gradient is not None:
        gsl_vector_free(state.gradient)
    if state.newton is not None:
        gsl_vector_free(state.newton)
    if state.qtf is not None:
        gsl_vector_free(state.qtf)
    if state.diag is not None:
        gsl_vector_free(state.diag)
    if state.tau is not None:
        gsl_vector_free(state.tau)
    if state.r is not None:
        gsl_matrix_free(state.r)
    if state.J is not None:
        gsl_matrix_free(state.J)
lmder_type = gsl_multifit_fdfsolver_type('lmder', 168, lmder_alloc, lmder_set, lmder_iterate, lmder_gradient, lmder_jac, lmder_free)
lmsder_type = gsl_multifit_fdfsolver_type('lmsder', 168, lmder_alloc, lmsder_set, lmsder_iterate, lmder_gradient, lmder_jac, lmder_free)
gsl_multifit_fdfsolver_lmder = lmder_type
gsl_multifit_fdfsolver_lmsder = lmsder_type
from ..blas.blas import gsl_blas_dnrm2, gsl_blas_idamax
from .._err import gsl_error
from ..linalg.qrpt import gsl_linalg_QRPT_decomp
from ..linalg.qr import gsl_linalg_QR_QTvec
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.rowcol import gsl_matrix_const_column
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..multifit.fdfsolver import gsl_multifit_eval_wdf, gsl_multifit_eval_wf
from ..multifit.fdjac import gsl_multifit_fdfsolver_dif_df
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..permutation.inline import gsl_permutation_get
from ..permutation.permute import gsl_permute_vector_inverse
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_all, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.oper import gsl_vector_scale
