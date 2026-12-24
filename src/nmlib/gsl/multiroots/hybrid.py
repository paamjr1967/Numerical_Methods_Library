"""Translated from multiroots/hybrid.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multiroot_fsolver_type

class hybrid_state_t(_Struct):
    __slots__ = ('iter', 'ncfail', 'ncsuc', 'nslow1', 'nslow2', 'fnorm', 'delta', 'J', 'q', 'r', 'tau', 'diag', 'qtf', 'newton', 'gradient', 'x_trial', 'f_trial', 'df', 'qtdf', 'rdx', 'w', 'v')

    def __init__(self, iter=0, ncfail=0, ncsuc=0, nslow1=0, nslow2=0, fnorm=0.0, delta=0.0, J=None, q=None, r=None, tau=None, diag=None, qtf=None, newton=None, gradient=None, x_trial=None, f_trial=None, df=None, qtdf=None, rdx=None, w=None, v=None):
        self.iter = iter
        self.ncfail = ncfail
        self.ncsuc = ncsuc
        self.nslow1 = nslow1
        self.nslow2 = nslow2
        self.fnorm = fnorm
        self.delta = delta
        self.J = J
        self.q = q
        self.r = r
        self.tau = tau
        self.diag = diag
        self.qtf = qtf
        self.newton = newton
        self.gradient = gradient
        self.x_trial = x_trial
        self.f_trial = f_trial
        self.df = df
        self.qtdf = qtdf
        self.rdx = rdx
        self.w = w
        self.v = v

    def copy(self):
        return hybrid_state_t(self.iter, self.ncfail, self.ncsuc, self.nslow1, self.nslow2, self.fnorm, self.delta, self.J, self.q, self.r, self.tau, self.diag, self.qtf, self.newton, self.gradient, self.x_trial, self.f_trial, self.df, self.qtdf, self.rdx, self.w, self.v)

def enorm(f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        e2 += fi * fi
    return _sqrt(e2)

def scaled_enorm(d, f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        di = d.data[0][d.data[1] + i * d.stride]
        u = di * fi
        e2 += u * u
    return _sqrt(e2)

def enorm_sum(a, b):
    e2 = 0.0
    n = a.size
    for i in range(n):
        ai = a.data[0][a.data[1] + i * a.stride]
        bi = b.data[0][b.data[1] + i * b.stride]
        u = ai + bi
        e2 += u * u
    return _sqrt(e2)

def compute_wv(qtdf, rdx, dx, diag, pnorm, w, v):
    n = qtdf.size
    for i in range(n):
        qtdfi = qtdf.data[0][qtdf.data[1] + i * qtdf.stride]
        rdxi = rdx.data[0][rdx.data[1] + i * rdx.stride]
        dxi = dx.data[0][dx.data[1] + i * dx.stride]
        diagi = diag.data[0][diag.data[1] + i * diag.stride]
        gsl_vector_set(w, i, (qtdfi - rdxi) / pnorm if pnorm else _fdiv(qtdfi - rdxi, pnorm))
        gsl_vector_set(v, i, diagi * diagi * dxi / pnorm if pnorm else _fdiv(diagi * diagi * dxi, pnorm))

def compute_df(f_trial, f, df):
    n = f.size
    for i in range(n):
        dfi = f_trial.data[0][f_trial.data[1] + i * f_trial.stride] - f.data[0][f.data[1] + i * f.stride]
        gsl_vector_set(df, i, dfi)

def compute_diag(J, diag):
    n = diag.size
    for j in range(n):
        sum = 0.0
        for i in range(n):
            Jij = J.data[0][J.data[1] + i * J.tda + j]
            sum += Jij * Jij
        if sum == 0.0:
            sum = 1.0
        gsl_vector_set(diag, j, _sqrt(sum))

def update_diag(J, diag):
    n = diag.size
    for j in range(n):
        sum = 0.0
        for i in range(n):
            Jij = J.data[0][J.data[1] + i * J.tda + j]
            sum += Jij * Jij
        if sum == 0.0:
            sum = 1.0
        cnorm = _sqrt(sum)
        diagj = diag.data[0][diag.data[1] + j * diag.stride]
        if cnorm > diagj:
            gsl_vector_set(diag, j, cnorm)

def compute_delta(diag, x):
    Dx = scaled_enorm(diag, x)
    factor = 100.0
    return factor * Dx if Dx > 0.0 else factor

def compute_actual_reduction(fnorm, fnorm1):
    if fnorm1 < fnorm:
        u = fnorm1 / fnorm if fnorm else _fdiv(fnorm1, fnorm)
        actred = 1.0 - u * u
    else:
        actred = -1.0
    return actred

def compute_predicted_reduction(fnorm, fnorm1):
    if fnorm1 < fnorm:
        u = fnorm1 / fnorm if fnorm else _fdiv(fnorm1, fnorm)
        prered = 1.0 - u * u
    else:
        prered = 0.0
    return prered

def compute_qtf(q, f, qtf):
    N = f.size
    for j in range(N):
        sum = 0.0
        for i in range(N):
            sum += q.data[0][q.data[1] + i * q.tda + j] * f.data[0][f.data[1] + i * f.stride]
        gsl_vector_set(qtf, j, sum)

def compute_rdx(r, dx, rdx):
    N = dx.size
    for i in range(N):
        sum = 0.0
        for j in range(i, N):
            sum += r.data[0][r.data[1] + i * r.tda + j] * dx.data[0][dx.data[1] + j * dx.stride]
        gsl_vector_set(rdx, i, sum)

def compute_trial_step(x, dx, x_trial):
    N = x.size
    for i in range(N):
        pi = dx.data[0][dx.data[1] + i * dx.stride]
        xi = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(x_trial, i, xi + pi)

def newton_direction(r, qtf, p):
    N = r.size2
    status = gsl_linalg_R_solve(r, qtf, p)
    for i in range(N):
        pi = p.data[0][p.data[1] + i * p.stride]
        gsl_vector_set(p, i, -pi)
    return status

def gradient_direction(r, qtf, diag, g):
    M = r.size1
    N = r.size2
    for j in range(M):
        sum = 0.0
        for i in range(N):
            sum += r.data[0][r.data[1] + i * r.tda + j] * qtf.data[0][qtf.data[1] + i * qtf.stride]
        dj = diag.data[0][diag.data[1] + j * diag.stride]
        gsl_vector_set(g, j, -sum / dj if dj else _fdiv(-sum, dj))

def minimum_step(gnorm, diag, g):
    N = g.size
    for i in range(N):
        gi = g.data[0][g.data[1] + i * g.stride]
        di = diag.data[0][diag.data[1] + i * diag.stride]
        gsl_vector_set(g, i, (gi / gnorm if gnorm else _fdiv(gi, gnorm)) / di if di else _fdiv(gi / gnorm if gnorm else _fdiv(gi, gnorm), di))

def compute_Rg(r, gradient, Rg):
    N = r.size2
    for i in range(N):
        sum = 0.0
        for j in range(i, N):
            gj = gradient.data[0][gradient.data[1] + j * gradient.stride]
            rij = r.data[0][r.data[1] + i * r.tda + j]
            sum += rij * gj
        gsl_vector_set(Rg, i, sum)

def scaled_addition(alpha, newton, beta, gradient, p):
    N = p.size
    for i in range(N):
        ni = newton.data[0][newton.data[1] + i * newton.stride]
        gi = gradient.data[0][gradient.data[1] + i * gradient.stride]
        gsl_vector_set(p, i, alpha * ni + beta * gi)

def dogleg(r, qtf, diag, delta, newton, gradient, p):
    newton_direction(r, qtf, newton)
    qnorm = scaled_enorm(diag, newton)
    if qnorm <= delta:
        gsl_vector_memcpy(p, newton)
        return 0
    gradient_direction(r, qtf, diag, gradient)
    gnorm = enorm(gradient)
    if gnorm == 0.0:
        alpha = delta / qnorm if qnorm else _fdiv(delta, qnorm)
        beta = 0.0
        scaled_addition(alpha, newton, beta, gradient, p)
        return 0
    minimum_step(gnorm, diag, gradient)
    compute_Rg(r, gradient, p)
    temp = enorm(p)
    sgnorm = (gnorm / temp if temp else _fdiv(gnorm, temp)) / temp if temp else _fdiv(gnorm / temp if temp else _fdiv(gnorm, temp), temp)
    if sgnorm > delta:
        alpha = 0.0
        beta = delta
        scaled_addition(alpha, newton, beta, gradient, p)
        return 0
    bnorm = enorm(qtf)
    bg = bnorm / gnorm if gnorm else _fdiv(bnorm, gnorm)
    bq = bnorm / qnorm if qnorm else _fdiv(bnorm, qnorm)
    dq = delta / qnorm if qnorm else _fdiv(delta, qnorm)
    dq2 = dq * dq
    sd = sgnorm / delta if delta else _fdiv(sgnorm, delta)
    sd2 = sd * sd
    t1 = bg * bq * sd
    u = t1 - dq
    t2 = t1 - dq * sd2 + _sqrt(u * u + (1.0 - dq2) * (1.0 - sd2))
    alpha = dq * (1.0 - sd2) / t2 if t2 else _fdiv(dq * (1.0 - sd2), t2)
    beta = (1.0 - alpha) * sgnorm
    scaled_addition(alpha, newton, beta, gradient, p)
    return 0

def hybrid_alloc(vstate, n):
    state = _ps(vstate, hybrid_state_t)
    J = gsl_matrix_calloc(n, n)
    if J is None:
        gsl_error('failed to allocate space for J', 8)
        return 8
    state.J = J
    q = gsl_matrix_calloc(n, n)
    if q is None:
        gsl_matrix_free(J)
        gsl_error('failed to allocate space for q', 8)
        return 8
    state.q = q
    r = gsl_matrix_calloc(n, n)
    if r is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_error('failed to allocate space for r', 8)
        return 8
    state.r = r
    tau = gsl_vector_calloc(n)
    if tau is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_error('failed to allocate space for tau', 8)
        return 8
    state.tau = tau
    diag = gsl_vector_calloc(n)
    if diag is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_error('failed to allocate space for diag', 8)
        return 8
    state.diag = diag
    qtf = gsl_vector_calloc(n)
    if qtf is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_error('failed to allocate space for qtf', 8)
        return 8
    state.qtf = qtf
    newton = gsl_vector_calloc(n)
    if newton is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_error('failed to allocate space for newton', 8)
        return 8
    state.newton = newton
    gradient = gsl_vector_calloc(n)
    if gradient is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_error('failed to allocate space for gradient', 8)
        return 8
    state.gradient = gradient
    x_trial = gsl_vector_calloc(n)
    if x_trial is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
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
        gsl_matrix_free(J)
        gsl_matrix_free(q)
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
        gsl_matrix_free(J)
        gsl_matrix_free(q)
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
    qtdf = gsl_vector_calloc(n)
    if qtdf is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_error('failed to allocate space for qtdf', 8)
        return 8
    state.qtdf = qtdf
    rdx = gsl_vector_calloc(n)
    if rdx is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(qtdf)
        gsl_error('failed to allocate space for rdx', 8)
        return 8
    state.rdx = rdx
    w = gsl_vector_calloc(n)
    if w is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(qtdf)
        gsl_vector_free(rdx)
        gsl_error('failed to allocate space for w', 8)
        return 8
    state.w = w
    v = gsl_vector_calloc(n)
    if v is None:
        gsl_matrix_free(J)
        gsl_matrix_free(q)
        gsl_matrix_free(r)
        gsl_vector_free(tau)
        gsl_vector_free(diag)
        gsl_vector_free(qtf)
        gsl_vector_free(newton)
        gsl_vector_free(gradient)
        gsl_vector_free(x_trial)
        gsl_vector_free(f_trial)
        gsl_vector_free(df)
        gsl_vector_free(qtdf)
        gsl_vector_free(rdx)
        gsl_vector_free(w)
        gsl_error('failed to allocate space for v', 8)
        return 8
    state.v = v
    return 0

def hybrid_set(vstate, func, x, f, dx):
    status = hybrid_set_impl(vstate, func, x, f, dx, 0)
    return status

def hybrids_set(vstate, func, x, f, dx):
    status = hybrid_set_impl(vstate, func, x, f, dx, 1)
    return status

def hybrid_set_impl(vstate, func, x, f, dx, scale):
    state = _ps(vstate, hybrid_state_t)
    J = state.J
    q = state.q
    r = state.r
    tau = state.tau
    diag = state.diag
    status = func.f(x, func.params, f)
    if status:
        return status
    status = gsl_multiroot_fdjacobian(func, x, f, 1.4901161193847656e-08, J)
    if status:
        return status
    state.iter = 1
    state.fnorm = enorm(f)
    state.ncfail = 0
    state.ncsuc = 0
    state.nslow1 = 0
    state.nslow2 = 0
    gsl_vector_set_all(dx, 0.0)
    if scale:
        compute_diag(J, diag)
    else:
        gsl_vector_set_all(diag, 1.0)
    state.delta = compute_delta(diag, x)
    status = gsl_linalg_QR_decomp(J, tau)
    if status:
        return status
    status = gsl_linalg_QR_unpack(J, tau, q, r)
    return status

def hybrid_iterate(vstate, func, x, f, dx):
    status = hybrid_iterate_impl(vstate, func, x, f, dx, 0)
    return status

def hybrids_iterate(vstate, func, x, f, dx):
    status = hybrid_iterate_impl(vstate, func, x, f, dx, 1)
    return status

def hybrid_iterate_impl(vstate, func, x, f, dx, scale):
    state = _ps(vstate, hybrid_state_t)
    fnorm = state.fnorm
    J = state.J
    q = state.q
    r = state.r
    tau = state.tau
    diag = state.diag
    qtf = state.qtf
    x_trial = state.x_trial
    f_trial = state.f_trial
    df = state.df
    qtdf = state.qtdf
    rdx = state.rdx
    w = state.w
    v = state.v
    p1 = 0.1
    p5 = 0.5
    p001 = 0.001
    p0001 = 0.0001
    compute_qtf(q, f, qtf)
    dogleg(r, qtf, diag, state.delta, state.newton, state.gradient, dx)
    compute_trial_step(x, dx, state.x_trial)
    pnorm = scaled_enorm(diag, dx)
    if state.iter == 1:
        if pnorm < state.delta:
            state.delta = pnorm
    status = func.f(x_trial, func.params, f_trial)
    if status != 0:
        return 9
    compute_df(f_trial, f, df)
    fnorm1 = enorm(f_trial)
    actred = compute_actual_reduction(fnorm, fnorm1)
    compute_rdx(r, dx, rdx)
    fnorm1p = enorm_sum(qtf, rdx)
    prered = compute_predicted_reduction(fnorm, fnorm1p)
    if prered > 0.0:
        ratio = actred / prered if prered else _fdiv(actred, prered)
    else:
        ratio = 0.0
    if ratio < p1:
        state.ncsuc = 0
        state.ncfail += 1
        state.delta *= p5
    else:
        state.ncfail = 0
        state.ncsuc += 1
        if ratio >= p5 or state.ncsuc > 1:
            state.delta = state.delta if state.delta > (pnorm / p5 if p5 else _fdiv(pnorm, p5)) else pnorm / p5 if p5 else _fdiv(pnorm, p5)
        if abs(ratio - 1.0) <= p1:
            state.delta = pnorm / p5 if p5 else _fdiv(pnorm, p5)
    if ratio >= p0001:
        gsl_vector_memcpy(x, x_trial)
        gsl_vector_memcpy(f, f_trial)
        state.fnorm = fnorm1
        state.iter += 1
    state.nslow1 += 1
    if actred >= p001:
        state.nslow1 = 0
    if actred >= p1:
        state.nslow2 = 0
    if state.ncfail == 2:
        gsl_multiroot_fdjacobian(func, x, f, 1.4901161193847656e-08, J)
        state.nslow2 += 1
        if state.iter == 1:
            if scale:
                compute_diag(J, diag)
            state.delta = compute_delta(diag, x)
        elif scale:
            update_diag(J, diag)
        gsl_linalg_QR_decomp(J, tau)
        gsl_linalg_QR_unpack(J, tau, q, r)
        return 0
    if pnorm > 0.0:
        compute_qtf(q, df, qtdf)
        compute_wv(qtdf, rdx, dx, diag, pnorm, w, v)
        gsl_linalg_QR_update(q, r, w, v)
    if state.nslow2 == 5:
        return 28
    if state.nslow1 == 10:
        return 27
    return 0

def hybrid_free(vstate):
    state = _ps(vstate, hybrid_state_t)
    gsl_vector_free(state.v)
    gsl_vector_free(state.w)
    gsl_vector_free(state.rdx)
    gsl_vector_free(state.qtdf)
    gsl_vector_free(state.df)
    gsl_vector_free(state.f_trial)
    gsl_vector_free(state.x_trial)
    gsl_vector_free(state.gradient)
    gsl_vector_free(state.newton)
    gsl_vector_free(state.qtf)
    gsl_vector_free(state.diag)
    gsl_vector_free(state.tau)
    gsl_matrix_free(state.r)
    gsl_matrix_free(state.q)
    gsl_matrix_free(state.J)
hybrid_type = gsl_multiroot_fsolver_type('hybrid', 176, hybrid_alloc, hybrid_set, hybrid_iterate, hybrid_free)
hybrids_type = gsl_multiroot_fsolver_type('hybrids', 176, hybrid_alloc, hybrids_set, hybrids_iterate, hybrid_free)
gsl_multiroot_fsolver_hybrid = hybrid_type
gsl_multiroot_fsolver_hybrids = hybrids_type
from .._err import gsl_error
from ..linalg.qr import gsl_linalg_QR_decomp, gsl_linalg_QR_unpack, gsl_linalg_QR_update, gsl_linalg_R_solve
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get
from ..multiroots.fdjac import gsl_multiroot_fdjacobian
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_all
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
