"""Translated from linalg/tridiag.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2002, 2004, 2007 Gerard Jungman, Brian Gough, David Necas
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def solve_tridiag(diag, d_stride, offdiag, o_stride, b, b_stride, x, x_stride, N):
    diag_b, diag_o = diag or _N
    offdiag_b, offdiag_o = offdiag or _N
    b_b, b_o = b or _N
    x_b, x_o = x or _N
    status = 0
    gamma = ([0.0] * N, 0)
    gamma_b, gamma_o = gamma or _N
    alpha = ([0.0] * N, 0)
    alpha_b, alpha_o = alpha or _N
    c = ([0.0] * N, 0)
    c_b, c_o = c or _N
    z = ([0.0] * N, 0)
    z_b, z_o = z or _N
    if N == 0:
        gsl_error('matrix size must be positive', 19)
        return 19
    elif ((gamma is None or alpha is None) or c is None) or z is None:
        gsl_error('failed to allocate working space', 8)
        return 8
    else:
        alpha_b[alpha_o] = diag_b[diag_o]
        gamma_b[gamma_o] = offdiag_b[offdiag_o] / alpha_b[alpha_o] if alpha_b[alpha_o] else _fdiv(offdiag_b[offdiag_o], alpha_b[alpha_o])
        if alpha_b[alpha_o] == 0.0:
            status = 12
        for i in range(1, N - 1 & 18446744073709551615):
            alpha_b[alpha_o + i] = diag_b[diag_o + d_stride * i] - offdiag_b[offdiag_o + o_stride * (i - 1)] * gamma_b[gamma_o + (i - 1)]
            gamma_b[gamma_o + i] = _fdiv(offdiag_b[offdiag_o + o_stride * i], alpha_b[alpha_o + i])
            if alpha_b[alpha_o + i] == 0.0:
                status = 12
        if N > 1:
            alpha_b[alpha_o + (N - 1)] = diag_b[diag_o + d_stride * (N - 1)] - offdiag_b[offdiag_o + o_stride * (N - 2)] * gamma_b[gamma_o + (N - 2)]
        z_b[z_o] = b_b[b_o]
        for i in range(1, N):
            z_b[z_o + i] = b_b[b_o + b_stride * i] - gamma_b[gamma_o + (i - 1)] * z_b[z_o + (i - 1)]
        for i in range(N):
            c_b[c_o + i] = _fdiv(z_b[z_o + i], alpha_b[alpha_o + i])
        x_b[x_o + x_stride * (N - 1)] = c_b[c_o + (N - 1)]
        if N >= 2:
            i = N - 2 & 18446744073709551615
            j = 0
            while j <= N - 2 & 18446744073709551615:
                x_b[x_o + x_stride * i] = c_b[c_o + i] - gamma_b[gamma_o + i] * x_b[x_o + x_stride * (i + 1)]
                j += 1
                i = i - 1 & 18446744073709551615
    if status == 12:
        gsl_error('matrix must be positive definite', status)
        return status
    return status

def solve_tridiag_nonsym(diag, d_stride, abovediag, a_stride, belowdiag, b_stride, rhs, r_stride, x, x_stride, N):
    diag_b, diag_o = diag or _N
    abovediag_b, abovediag_o = abovediag or _N
    belowdiag_b, belowdiag_o = belowdiag or _N
    rhs_b, rhs_o = rhs or _N
    x_b, x_o = x or _N
    status = 0
    alpha = ([0.0] * N, 0)
    alpha_b, alpha_o = alpha or _N
    z = ([0.0] * N, 0)
    z_b, z_o = z or _N
    if alpha is None or z is None:
        gsl_error('failed to allocate working space', 8)
        return 8
    else:
        alpha_b[alpha_o] = diag_b[diag_o]
        z_b[z_o] = rhs_b[rhs_o]
        if alpha_b[alpha_o] == 0.0:
            status = 12
        for i in range(1, N):
            t = _fdiv(belowdiag_b[belowdiag_o + b_stride * (i - 1)], alpha_b[alpha_o + (i - 1)])
            alpha_b[alpha_o + i] = diag_b[diag_o + d_stride * i] - t * abovediag_b[abovediag_o + a_stride * (i - 1)]
            z_b[z_o + i] = rhs_b[rhs_o + r_stride * i] - t * z_b[z_o + (i - 1)]
            if alpha_b[alpha_o + i] == 0.0:
                status = 12
        x_b[x_o + x_stride * (N - 1)] = _fdiv(z_b[z_o + (N - 1)], alpha_b[alpha_o + (N - 1)])
        if N >= 2:
            i = N - 2 & 18446744073709551615
            j = 0
            while j <= N - 2 & 18446744073709551615:
                x_b[x_o + x_stride * i] = _fdiv(z_b[z_o + i] - abovediag_b[abovediag_o + a_stride * i] * x_b[x_o + x_stride * (i + 1)], alpha_b[alpha_o + i])
                j += 1
                i = i - 1 & 18446744073709551615
    if status == 12:
        gsl_error('matrix must be positive definite', status)
        return status
    return status

def solve_cyc_tridiag(diag, d_stride, offdiag, o_stride, b, b_stride, x, x_stride, N):
    diag_b, diag_o = diag or _N
    offdiag_b, offdiag_o = offdiag or _N
    b_b, b_o = b or _N
    x_b, x_o = x or _N
    status = 0
    delta = ([0.0] * N, 0)
    delta_b, delta_o = delta or _N
    gamma = ([0.0] * N, 0)
    gamma_b, gamma_o = gamma or _N
    alpha = ([0.0] * N, 0)
    alpha_b, alpha_o = alpha or _N
    c = ([0.0] * N, 0)
    c_b, c_o = c or _N
    z = ([0.0] * N, 0)
    z_b, z_o = z or _N
    if (((delta is None or gamma is None) or alpha is None) or c is None) or z is None:
        gsl_error('failed to allocate working space', 8)
        return 8
    else:
        sum = 0.0
        if N == 1:
            x_b[x_o] = b_b[b_o] / diag_b[diag_o] if diag_b[diag_o] else _fdiv(b_b[b_o], diag_b[diag_o])
            return 0
        alpha_b[alpha_o] = diag_b[diag_o]
        gamma_b[gamma_o] = offdiag_b[offdiag_o] / alpha_b[alpha_o] if alpha_b[alpha_o] else _fdiv(offdiag_b[offdiag_o], alpha_b[alpha_o])
        delta_b[delta_o] = offdiag_b[offdiag_o + o_stride * (N - 1)] / alpha_b[alpha_o] if alpha_b[alpha_o] else _fdiv(offdiag_b[offdiag_o + o_stride * (N - 1)], alpha_b[alpha_o])
        if alpha_b[alpha_o] == 0.0:
            status = 12
        for i in range(1, N - 2 & 18446744073709551615):
            alpha_b[alpha_o + i] = diag_b[diag_o + d_stride * i] - offdiag_b[offdiag_o + o_stride * (i - 1)] * gamma_b[gamma_o + (i - 1)]
            gamma_b[gamma_o + i] = _fdiv(offdiag_b[offdiag_o + o_stride * i], alpha_b[alpha_o + i])
            delta_b[delta_o + i] = _fdiv(-delta_b[delta_o + (i - 1)] * offdiag_b[offdiag_o + o_stride * (i - 1)], alpha_b[alpha_o + i])
            if alpha_b[alpha_o + i] == 0.0:
                status = 12
        for i in range(N - 2 & 18446744073709551615):
            sum += alpha_b[alpha_o + i] * delta_b[delta_o + i] * delta_b[delta_o + i]
        alpha_b[alpha_o + (N - 2)] = diag_b[diag_o + d_stride * (N - 2)] - offdiag_b[offdiag_o + o_stride * (N - 3)] * gamma_b[gamma_o + (N - 3)]
        gamma_b[gamma_o + (N - 2)] = _fdiv(offdiag_b[offdiag_o + o_stride * (N - 2)] - offdiag_b[offdiag_o + o_stride * (N - 3)] * delta_b[delta_o + (N - 3)], alpha_b[alpha_o + (N - 2)])
        alpha_b[alpha_o + (N - 1)] = diag_b[diag_o + d_stride * (N - 1)] - sum - alpha_b[alpha_o + (N - 2)] * gamma_b[gamma_o + (N - 2)] * gamma_b[gamma_o + (N - 2)]
        z_b[z_o] = b_b[b_o]
        for i in range(1, N - 1 & 18446744073709551615):
            z_b[z_o + i] = b_b[b_o + b_stride * i] - z_b[z_o + (i - 1)] * gamma_b[gamma_o + (i - 1)]
        sum = 0.0
        for i in range(N - 2 & 18446744073709551615):
            sum += delta_b[delta_o + i] * z_b[z_o + i]
        z_b[z_o + (N - 1)] = b_b[b_o + b_stride * (N - 1)] - sum - gamma_b[gamma_o + (N - 2)] * z_b[z_o + (N - 2)]
        for i in range(N):
            c_b[c_o + i] = _fdiv(z_b[z_o + i], alpha_b[alpha_o + i])
        x_b[x_o + x_stride * (N - 1)] = c_b[c_o + (N - 1)]
        x_b[x_o + x_stride * (N - 2)] = c_b[c_o + (N - 2)] - gamma_b[gamma_o + (N - 2)] * x_b[x_o + x_stride * (N - 1)]
        if N >= 3:
            i = N - 3 & 18446744073709551615
            j = 0
            while j <= N - 3 & 18446744073709551615:
                x_b[x_o + x_stride * i] = c_b[c_o + i] - gamma_b[gamma_o + i] * x_b[x_o + x_stride * (i + 1)] - delta_b[delta_o + i] * x_b[x_o + x_stride * (N - 1)]
                j += 1
                i = i - 1 & 18446744073709551615
    if status == 12:
        gsl_error('matrix must be positive definite', status)
        return status
    return status

def solve_cyc_tridiag_nonsym(diag, d_stride, abovediag, a_stride, belowdiag, b_stride, rhs, r_stride, x, x_stride, N):
    diag_b, diag_o = diag or _N
    abovediag_b, abovediag_o = abovediag or _N
    belowdiag_b, belowdiag_o = belowdiag or _N
    rhs_b, rhs_o = rhs or _N
    x_b, x_o = x or _N
    status = 0
    alpha = ([0.0] * N, 0)
    alpha_b, alpha_o = alpha or _N
    zb = ([0.0] * N, 0)
    zb_b, zb_o = zb or _N
    zu = ([0.0] * N, 0)
    zu_b, zu_o = zu or _N
    w = ([0.0] * N, 0)
    w_b, w_o = w or _N
    if ((alpha is None or zb is None) or zu is None) or w is None:
        gsl_error('failed to allocate working space', 8)
        return 8
    else:
        zb_b[zb_o] = rhs_b[rhs_o]
        if diag_b[diag_o] != 0.0:
            beta = -diag_b[diag_o]
        else:
            beta = 1.0
        q = 1.0 - _fdiv(abovediag_b[abovediag_o] * belowdiag_b[belowdiag_o], diag_b[diag_o] * diag_b[diag_o + d_stride])
        if abs(q / beta if beta else _fdiv(q, beta)) > 0.5 and abs(q / beta if beta else _fdiv(q, beta)) < 2.0:
            beta *= 0.5 if abs(q / beta if beta else _fdiv(q, beta)) < 1.0 else 2.0
        zu_b[zu_o] = beta
        alpha_b[alpha_o] = diag_b[diag_o] - beta
        if alpha_b[alpha_o] == 0.0:
            status = 12
        i = 1
        while i + 1 < N:
            t = _fdiv(belowdiag_b[belowdiag_o + b_stride * (i - 1)], alpha_b[alpha_o + (i - 1)])
            alpha_b[alpha_o + i] = diag_b[diag_o + d_stride * i] - t * abovediag_b[abovediag_o + a_stride * (i - 1)]
            zb_b[zb_o + i] = rhs_b[rhs_o + r_stride * i] - t * zb_b[zb_o + (i - 1)]
            zu_b[zu_o + i] = -t * zu_b[zu_o + (i - 1)]
            if alpha_b[alpha_o + i] == 0.0:
                status = 12
            i += 1
        i = N - 1 & 18446744073709551615
        t = _fdiv(belowdiag_b[belowdiag_o + b_stride * (i - 1)], alpha_b[alpha_o + (i - 1)])
        alpha_b[alpha_o + i] = diag_b[diag_o + d_stride * i] - (abovediag_b[abovediag_o + a_stride * i] * belowdiag_b[belowdiag_o + b_stride * i] / beta if beta else _fdiv(abovediag_b[abovediag_o + a_stride * i] * belowdiag_b[belowdiag_o + b_stride * i], beta)) - t * abovediag_b[abovediag_o + a_stride * (i - 1)]
        zb_b[zb_o + i] = rhs_b[rhs_o + r_stride * i] - t * zb_b[zb_o + (i - 1)]
        zu_b[zu_o + i] = abovediag_b[abovediag_o + a_stride * i] - t * zu_b[zu_o + (i - 1)]
        if alpha_b[alpha_o + i] == 0.0:
            status = 12
        w_b[w_o + (N - 1)] = _fdiv(zu_b[zu_o + (N - 1)], alpha_b[alpha_o + (N - 1)])
        x_b[x_o + x_stride * (N - 1)] = _fdiv(zb_b[zb_o + (N - 1)], alpha_b[alpha_o + (N - 1)])
        i = N - 2 & 18446744073709551615
        j = 0
        while j <= N - 2 & 18446744073709551615:
            w_b[w_o + i] = _fdiv(zu_b[zu_o + i] - abovediag_b[abovediag_o + a_stride * i] * w_b[w_o + (i + 1)], alpha_b[alpha_o + i])
            x_b[x_o + i * x_stride] = _fdiv(zb_b[zb_o + i] - abovediag_b[abovediag_o + a_stride * i] * x_b[x_o + x_stride * (i + 1)], alpha_b[alpha_o + i])
            j += 1
            i = i - 1 & 18446744073709551615
        vw = w_b[w_o] + (belowdiag_b[belowdiag_o + b_stride * (N - 1)] / beta if beta else _fdiv(belowdiag_b[belowdiag_o + b_stride * (N - 1)], beta)) * w_b[w_o + (N - 1)]
        vx = x_b[x_o] + (belowdiag_b[belowdiag_o + b_stride * (N - 1)] / beta if beta else _fdiv(belowdiag_b[belowdiag_o + b_stride * (N - 1)], beta)) * x_b[x_o + x_stride * (N - 1)]
        if vw + 1.0 == 0.0:
            status = 12
        for i in range(N):
            x_b[x_o + i * x_stride] -= _fdiv(vx, 1.0 + vw) * w_b[w_o + i]
        else:
            i = max(0, N)
    if status == 12:
        gsl_error('matrix must be positive definite', status)
        return status
    return status

def gsl_linalg_solve_symm_tridiag(diag, offdiag, rhs, solution):
    if diag.size != rhs.size:
        gsl_error('size of diag must match rhs', 19)
        return 19
    elif offdiag.size != rhs.size - 1 & 18446744073709551615:
        gsl_error('size of offdiag must match rhs-1', 19)
        return 19
    elif solution.size != rhs.size:
        gsl_error('size of solution must match rhs', 19)
        return 19
    else:
        return solve_tridiag(diag.data, diag.stride, offdiag.data, offdiag.stride, rhs.data, rhs.stride, solution.data, solution.stride, diag.size)

def gsl_linalg_solve_tridiag(diag, abovediag, belowdiag, rhs, solution):
    if diag.size != rhs.size:
        gsl_error('size of diag must match rhs', 19)
        return 19
    elif abovediag.size != rhs.size - 1 & 18446744073709551615:
        gsl_error('size of abovediag must match rhs-1', 19)
        return 19
    elif belowdiag.size != rhs.size - 1 & 18446744073709551615:
        gsl_error('size of belowdiag must match rhs-1', 19)
        return 19
    elif solution.size != rhs.size:
        gsl_error('size of solution must match rhs', 19)
        return 19
    else:
        return solve_tridiag_nonsym(diag.data, diag.stride, abovediag.data, abovediag.stride, belowdiag.data, belowdiag.stride, rhs.data, rhs.stride, solution.data, solution.stride, diag.size)

def gsl_linalg_solve_symm_cyc_tridiag(diag, offdiag, rhs, solution):
    if diag.size != rhs.size:
        gsl_error('size of diag must match rhs', 19)
        return 19
    elif offdiag.size != rhs.size:
        gsl_error('size of offdiag must match rhs', 19)
        return 19
    elif solution.size != rhs.size:
        gsl_error('size of solution must match rhs', 19)
        return 19
    elif diag.size < 3:
        gsl_error('size of cyclic system must be 3 or more', 19)
        return 19
    else:
        return solve_cyc_tridiag(diag.data, diag.stride, offdiag.data, offdiag.stride, rhs.data, rhs.stride, solution.data, solution.stride, diag.size)

def gsl_linalg_solve_cyc_tridiag(diag, abovediag, belowdiag, rhs, solution):
    if diag.size != rhs.size:
        gsl_error('size of diag must match rhs', 19)
        return 19
    elif abovediag.size != rhs.size:
        gsl_error('size of abovediag must match rhs', 19)
        return 19
    elif belowdiag.size != rhs.size:
        gsl_error('size of belowdiag must match rhs', 19)
        return 19
    elif solution.size != rhs.size:
        gsl_error('size of solution must match rhs', 19)
        return 19
    elif diag.size < 3:
        gsl_error('size of cyclic system must be 3 or more', 19)
        return 19
    else:
        return solve_cyc_tridiag_nonsym(diag.data, diag.stride, abovediag.data, abovediag.stride, belowdiag.data, belowdiag.stride, rhs.data, rhs.stride, solution.data, solution.stride, diag.size)
from .._err import gsl_error
