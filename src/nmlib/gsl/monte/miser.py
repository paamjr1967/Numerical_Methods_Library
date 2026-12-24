"""Translated from monte/miser.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Michael Booth
Copyright (C) 2009 Brian Gough
Author: MJB
Modified by Brian Gough 12/2000
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _inf, _int, _pow, _setb, _sqrt
from .._types import gsl_monte_miser_state

def gsl_monte_miser_integrate(f, xl, xu, dim, calls, r, state, result, abserr):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    min_calls = state.min_calls
    res_est = [0.0]
    err_est = [0.0]
    res_r = [0.0]
    err_r = [0.0]
    res_l = [0.0]
    err_l = [0.0]
    x = state.x
    x_b, x_o = x or _N
    xmid = state.xmid
    sigma_l = state.sigma_l
    sigma_l_b, sigma_l_o = sigma_l or _N
    sigma_r = state.sigma_r
    sigma_r_b, sigma_r_o = sigma_r or _N
    if dim != state.dim:
        gsl_error('number of dimensions must match allocated size', 4)
        return 4
    for i in range(dim):
        if xu_b[xu_o + i] <= xl_b[xl_o + i]:
            gsl_error('xu must be greater than xl', 4)
            return 4
        if xu_b[xu_o + i] - xl_b[xl_o + i] > 1.7976931348623157e+308:
            gsl_error('Range of integration is too large, please rescale', 4)
            return 4
    if state.alpha < 0.0:
        gsl_error('alpha must be non-negative', 4)
        return 4
    vol = 1.0
    for i in range(dim):
        vol *= xu_b[xu_o + i] - xl_b[xl_o + i]
    if calls < state.min_calls_per_bisection:
        m = 0.0
        q = 0.0
        if calls < 2:
            gsl_error('insufficient calls for subvolume', 5)
            return 5
        for n in range(calls):
            for i in range(dim):
                x_b[x_o + i] = xl_b[xl_o + i] + gsl_rng_uniform_pos(r) * (xu_b[xu_o + i] - xl_b[xl_o + i])
            fval = f.f(x, f.dim, f.params)
            d = fval - m
            m += _fdiv(d, n + 1.0)
            q += d * d * _fdiv(n, n + 1.0)
        result[0][result[1]] = vol * m
        abserr[0][abserr[1]] = vol * _sqrt(_fdiv(q, calls * (calls - 1.0)))
        return 0
    estimate_calls = _int(float(min_calls) if min_calls > calls * state.estimate_frac else calls * state.estimate_frac)
    if estimate_calls < 4 * dim:
        gsl_error('insufficient calls to sample all halfspaces', 7)
        return 7
    for i in range(dim):
        s = state.dither if gsl_rng_uniform(r) - 0.5 >= 0.0 else -state.dither
        state.xmid[0][state.xmid[1] + i] = (0.5 + s) * xl_b[xl_o + i] + (0.5 - s) * xu_b[xu_o + i]
    estimate_corrmc(f, xl, xu, dim, estimate_calls, r, state, (res_est, 0), (err_est, 0), xmid, sigma_l, sigma_r)
    calls = calls - estimate_calls & 18446744073709551615
    best_var = 1.7976931348623157e+308
    beta = _fdiv(2.0, 1.0 + state.alpha)
    found_best = 0
    i_bisect = 0
    weight_r = 1.0
    weight_l = weight_r
    for i in range(dim):
        if sigma_l_b[sigma_l_o + i] >= 0.0 and sigma_r_b[sigma_r_o + i] >= 0.0:
            var = _pow(sigma_l_b[sigma_l_o + i], beta) + _pow(sigma_r_b[sigma_r_o + i], beta)
            if var <= best_var:
                found_best = 1
                best_var = var
                i_bisect = i
                weight_l = _pow(sigma_l_b[sigma_l_o + i], beta)
                weight_r = _pow(sigma_r_b[sigma_r_o + i], beta)
                if weight_l == 0.0 and weight_r == 0.0:
                    weight_l = 1.0
                    weight_r = 1.0
        else:
            if sigma_l_b[sigma_l_o + i] < 0.0:
                gsl_error('no points in left-half space!', 7)
                return 7
            if sigma_r_b[sigma_r_o + i] < 0.0:
                gsl_error('no points in right-half space!', 7)
                return 7
    if not found_best:
        i_bisect = gsl_rng_uniform_int(r, dim)
    xbi_l = xl_b[xl_o + i_bisect]
    xbi_m = xmid[0][xmid[1] + i_bisect]
    xbi_r = xu_b[xu_o + i_bisect]
    fraction_l = abs(_fdiv(xbi_m - xbi_l, xbi_r - xbi_l))
    fraction_r = 1.0 - fraction_l
    a = fraction_l * weight_l
    b = fraction_r * weight_r
    calls_l = _int(min_calls + _fdiv((calls - 2 * min_calls & 18446744073709551615) * a, a + b))
    calls_r = _int(min_calls + _fdiv((calls - 2 * min_calls & 18446744073709551615) * b, a + b))
    xu_tmp = ([0.0] * dim, 0)
    xu_tmp_b, xu_tmp_o = xu_tmp or _N
    if xu_tmp is None:
        gsl_error('out of memory for left workspace', 8)
        return 0
    for i in range(dim):
        xu_tmp_b[xu_tmp_o + i] = xu_b[xu_o + i]
    xu_tmp_b[xu_tmp_o + i_bisect] = xbi_m
    status = gsl_monte_miser_integrate(f, xl, xu_tmp, dim, calls_l, r, state, (res_l, 0), (err_l, 0))
    if status != 0:
        return status
    xl_tmp = ([0.0] * dim, 0)
    xl_tmp_b, xl_tmp_o = xl_tmp or _N
    if xl_tmp is None:
        gsl_error('out of memory for right workspace', 8)
        return 0
    for i in range(dim):
        xl_tmp_b[xl_tmp_o + i] = xl_b[xl_o + i]
    xl_tmp_b[xl_tmp_o + i_bisect] = xbi_m
    status = gsl_monte_miser_integrate(f, xl_tmp, xu, dim, calls_r, r, state, (res_r, 0), (err_r, 0))
    if status != 0:
        return status
    result[0][result[1]] = res_l[0] + res_r[0]
    abserr[0][abserr[1]] = _sqrt(err_l[0] * err_l[0] + err_r[0] * err_r[0])
    return 0

def gsl_monte_miser_alloc(dim):
    s = gsl_monte_miser_state()
    if s is None:
        gsl_error('failed to allocate space for miser state struct', 8)
        return None
    s.x = ([0.0] * dim, 0)
    if s.x is None:
        gsl_error('failed to allocate space for x', 8)
        return None
    s.xmid = ([0.0] * dim, 0)
    if s.xmid is None:
        gsl_error('failed to allocate space for xmid', 8)
        return None
    s.sigma_l = ([0.0] * dim, 0)
    if s.sigma_l is None:
        gsl_error('failed to allocate space for sigma_l', 8)
        return None
    s.sigma_r = ([0.0] * dim, 0)
    if s.sigma_r is None:
        gsl_error('failed to allocate space for sigma_r', 8)
        return None
    s.fmax_l = ([0.0] * dim, 0)
    if s.fmax_l is None:
        gsl_error('failed to allocate space for fmax_l', 8)
        return None
    s.fmax_r = ([0.0] * dim, 0)
    if s.fmax_r is None:
        gsl_error('failed to allocate space for fmax_r', 8)
        return None
    s.fmin_l = ([0.0] * dim, 0)
    if s.fmin_l is None:
        gsl_error('failed to allocate space for fmin_l', 8)
        return None
    s.fmin_r = ([0.0] * dim, 0)
    if s.fmin_r is None:
        gsl_error('failed to allocate space for fmin_r', 8)
        return None
    s.fsum_l = ([0.0] * dim, 0)
    if s.fsum_l is None:
        gsl_error('failed to allocate space for fsum_l', 8)
        return None
    s.fsum_r = ([0.0] * dim, 0)
    if s.fsum_r is None:
        gsl_error('failed to allocate space for fsum_r', 8)
        return None
    s.fsum2_l = ([0.0] * dim, 0)
    if s.fsum2_l is None:
        gsl_error('failed to allocate space for fsum2_l', 8)
        return None
    s.fsum2_r = ([0.0] * dim, 0)
    if s.fsum2_r is None:
        gsl_error('failed to allocate space for fsum2_r', 8)
        return None
    s.hits_r = ([0] * dim, 0)
    if s.hits_r is None:
        gsl_error('failed to allocate space for fsum2_r', 8)
        return None
    s.hits_l = ([0] * dim, 0)
    if s.hits_l is None:
        gsl_error('failed to allocate space for fsum2_r', 8)
        return None
    s.dim = dim
    gsl_monte_miser_init(s)
    return s

def gsl_monte_miser_init(s):
    s.min_calls = 16 * s.dim
    s.min_calls_per_bisection = 32 * s.min_calls
    s.estimate_frac = 0.1
    s.alpha = 2.0
    s.dither = 0.0
    return 0

def gsl_monte_miser_free(s):
    if not s is not None:
        return

def gsl_monte_miser_params_get(s, p):
    p.estimate_frac = s.estimate_frac
    p.min_calls = s.min_calls
    p.min_calls_per_bisection = s.min_calls_per_bisection
    p.alpha = s.alpha
    p.dither = s.dither

def gsl_monte_miser_params_set(s, p):
    s.estimate_frac = p.estimate_frac
    s.min_calls = p.min_calls
    s.min_calls_per_bisection = p.min_calls_per_bisection
    s.alpha = p.alpha
    s.dither = p.dither

def estimate_corrmc(f, xl, xu, dim, calls, r, state, result, abserr, xmid, sigma_l, sigma_r):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    xmid_b, xmid_o = xmid or _N
    sigma_l_b, sigma_l_o = sigma_l or _N
    sigma_r_b, sigma_r_o = sigma_r or _N
    x = state.x
    x_b, x_o = x or _N
    fsum_l = state.fsum_l
    fsum_l_b, fsum_l_o = fsum_l or _N
    fsum_r = state.fsum_r
    fsum_r_b, fsum_r_o = fsum_r or _N
    fsum2_l = state.fsum2_l
    fsum2_l_b, fsum2_l_o = fsum2_l or _N
    fsum2_r = state.fsum2_r
    fsum2_r_b, fsum2_r_o = fsum2_r or _N
    hits_l = state.hits_l
    hits_l_b, hits_l_o = hits_l or _N
    hits_r = state.hits_r
    hits_r_b, hits_r_o = hits_r or _N
    m = 0.0
    q = 0.0
    vol = 1.0
    for i in range(dim):
        vol *= xu_b[xu_o + i] - xl_b[xl_o + i]
        hits_l_b[hits_l_o + i] = _setb(hits_r_b, hits_r_o + i, 0)
        fsum_l_b[fsum_l_o + i] = _setb(fsum_r_b, fsum_r_o + i, 0.0)
        fsum2_l_b[fsum2_l_o + i] = _setb(fsum2_r_b, fsum2_r_o + i, 0.0)
        sigma_l_b[sigma_l_o + i] = _setb(sigma_r_b, sigma_r_o + i, -1.0)
    for n in range(calls):
        j = n // 2 % dim
        side = n % 2
        for i in range(dim):
            z = gsl_rng_uniform_pos(r)
            if i != j:
                x_b[x_o + i] = xl_b[xl_o + i] + z * (xu_b[xu_o + i] - xl_b[xl_o + i])
            elif side == 0:
                x_b[x_o + i] = xmid_b[xmid_o + i] + z * (xu_b[xu_o + i] - xmid_b[xmid_o + i])
            else:
                x_b[x_o + i] = xl_b[xl_o + i] + z * (xmid_b[xmid_o + i] - xl_b[xl_o + i])
        fval = f.f(x, f.dim, f.params)
        d = fval - m
        m += _fdiv(d, n + 1.0)
        q += d * d * _fdiv(n, n + 1.0)
        for i in range(dim):
            if x_b[x_o + i] <= xmid_b[xmid_o + i]:
                fsum_l_b[fsum_l_o + i] += fval
                fsum2_l_b[fsum2_l_o + i] += fval * fval
                hits_l_b[hits_l_o + i] += 1
            else:
                fsum_r_b[fsum_r_o + i] += fval
                fsum2_r_b[fsum2_r_o + i] += fval * fval
                hits_r_b[hits_r_o + i] += 1
    for i in range(dim):
        fraction_l = _fdiv(xmid_b[xmid_o + i] - xl_b[xl_o + i], xu_b[xu_o + i] - xl_b[xl_o + i])
        if hits_l_b[hits_l_o + i] > 0:
            fsum_l_b[fsum_l_o + i] = _fdiv(fsum_l_b[fsum_l_o + i], hits_l_b[hits_l_o + i])
            sigma_l_b[sigma_l_o + i] = _sqrt(fsum2_l_b[fsum2_l_o + i] - _fdiv(fsum_l_b[fsum_l_o + i] * fsum_l_b[fsum_l_o + i], hits_l_b[hits_l_o + i]))
            sigma_l_b[sigma_l_o + i] *= _fdiv(fraction_l * vol, hits_l_b[hits_l_o + i])
        if hits_r_b[hits_r_o + i] > 0:
            fsum_r_b[fsum_r_o + i] = _fdiv(fsum_r_b[fsum_r_o + i], hits_r_b[hits_r_o + i])
            sigma_r_b[sigma_r_o + i] = _sqrt(fsum2_r_b[fsum2_r_o + i] - _fdiv(fsum_r_b[fsum_r_o + i] * fsum_r_b[fsum_r_o + i], hits_r_b[hits_r_o + i]))
            sigma_r_b[sigma_r_o + i] *= _fdiv((1.0 - fraction_l) * vol, hits_r_b[hits_r_o + i])
    result[0][result[1]] = vol * m
    if calls < 2:
        abserr[0][abserr[1]] = _inf
    else:
        abserr[0][abserr[1]] = vol * _sqrt(_fdiv(q, calls * (calls - 1.0)))
    return 0
from .._err import gsl_error
from ..rng.inline import gsl_rng_uniform, gsl_rng_uniform_int, gsl_rng_uniform_pos
