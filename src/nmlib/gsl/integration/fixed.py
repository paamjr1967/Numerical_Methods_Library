"""Translated from integration/fixed.c of the GNU Scientific Library 2.9.
Copyright (C) 2017 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _pow, _sqrt
from .._types import gsl_integration_fixed_params, gsl_integration_fixed_workspace

def gsl_integration_fixed_alloc(type_, n, a, b, alpha, beta):
    if n < 1:
        gsl_error('workspace size n must be at least 1', 1)
        return None
    w = gsl_integration_fixed_workspace()
    if w is None:
        gsl_error('unable to allocate workspace', 8)
        return None
    w.weights = ([0.0] * n, 0)
    if w.weights is None:
        gsl_integration_fixed_free(w)
        gsl_error('unable to allocate weights', 8)
        return None
    w.x = ([0.0] * n, 0)
    if w.x is None:
        gsl_integration_fixed_free(w)
        gsl_error('unable to allocate x', 8)
        return None
    w.diag = ([0.0] * n, 0)
    if w.diag is None:
        gsl_integration_fixed_free(w)
        gsl_error('unable to allocate diag', 8)
        return None
    w.subdiag = ([0.0] * n, 0)
    if w.subdiag is None:
        gsl_integration_fixed_free(w)
        gsl_error('unable to allocate subdiag', 8)
        return None
    w.n = n
    w.type_ = type_
    status = fixed_compute(a, b, alpha, beta, w)
    if status:
        gsl_integration_fixed_free(w)
        gsl_error('error in integration parameters', 1)
        return None
    return w

def gsl_integration_fixed_free(w):
    pass

def gsl_integration_fixed_n(w):
    return w.n

def gsl_integration_fixed_nodes(w):
    return w.x

def gsl_integration_fixed_weights(w):
    return w.weights

def gsl_integration_fixed(func, result, w):
    n = w.n
    sum = 0.0
    for i in range(n):
        fi = func.function(w.x[0][w.x[1] + i], func.params)
        sum += w.weights[0][w.weights[1] + i] * fi
    result[0][result[1]] = sum
    return 0

def fixed_compute(a, b, alpha, beta, w):
    n = w.n
    params = gsl_integration_fixed_params()
    params.a = a
    params.b = b
    params.alpha = alpha
    params.beta = beta
    s = w.type_.check(n, params)
    if s:
        return s
    s = w.type_.init(n, w.diag, w.subdiag, params)
    if s:
        return s
    if params.zemu <= 0.0:
        gsl_error('zeroth moment must be positive', 4)
        return 4
    for i in range(n):
        w.x[0][w.x[1] + i] = w.diag[0][w.diag[1] + i]
    w.weights[0][w.weights[1]] = _sqrt(params.zemu)
    for i in range(1, n):
        w.weights[0][w.weights[1] + i] = 0.0
    s = imtqlx(n, w.x, w.subdiag, w.weights)
    if s:
        return s
    for i in range(n):
        w.weights[0][w.weights[1] + i] = w.weights[0][w.weights[1] + i] * w.weights[0][w.weights[1] + i]
    p = _pow(params.slp, params.al + params.be + 1.0)
    for k in range(n):
        w.x[0][w.x[1] + k] = params.shft + params.slp * w.x[0][w.x[1] + k]
        w.weights[0][w.weights[1] + k] = w.weights[0][w.weights[1] + k] * p
    return 0

def imtqlx(n, d, e, z):
    d_b, d_o = d or _N
    e_b, e_o = e or _N
    z_b, z_o = z or _N
    itn = 30
    if n == 1:
        return 0
    e_b[e_o + (n - 1)] = 0.0
    for l in range(1, n + 1):
        j = 0
        while True:
            for m in range(l, n + 1):
                if m == n:
                    break
                if abs(e_b[e_o + (m - 1)]) <= 2.220446049250313e-16 * (abs(d_b[d_o + (m - 1)]) + abs(d_b[d_o + m])):
                    break
            else:
                m = max(l, n + 1)
            p = d_b[d_o + (l - 1)]
            if m == l:
                break
            if itn <= j:
                return 11
            j = j + 1
            g = _fdiv(d_b[d_o + l] - p, 2.0 * e_b[e_o + (l - 1)])
            r = _sqrt(g * g + 1.0)
            g = d_b[d_o + (m - 1)] - p + _fdiv(e_b[e_o + (l - 1)], g + abs(r) * (1 if g >= 0.0 else -1))
            s = 1.0
            c = 1.0
            p = 0.0
            mml = m - l
            for ii in range(1, mml + 1):
                i = m - ii
                f = s * e_b[e_o + (i - 1)]
                b = c * e_b[e_o + (i - 1)]
                if abs(g) <= abs(f):
                    c = g / f if f else _fdiv(g, f)
                    r = _sqrt(c * c + 1.0)
                    e_b[e_o + i] = f * r
                    s = 1.0 / r if r else _fdiv(1.0, r)
                    c = c * s
                else:
                    s = f / g if g else _fdiv(f, g)
                    r = _sqrt(s * s + 1.0)
                    e_b[e_o + i] = g * r
                    c = 1.0 / r if r else _fdiv(1.0, r)
                    s = s * c
                g = d_b[d_o + i] - p
                r = (d_b[d_o + (i - 1)] - g) * s + 2.0 * c * b
                p = s * r
                d_b[d_o + i] = g + p
                g = c * r - b
                f = z_b[z_o + i]
                z_b[z_o + i] = s * z_b[z_o + (i - 1)] + c * f
                z_b[z_o + (i - 1)] = c * z_b[z_o + (i - 1)] - s * f
            d_b[d_o + (l - 1)] = d_b[d_o + (l - 1)] - p
            e_b[e_o + (l - 1)] = g
            e_b[e_o + (m - 1)] = 0.0
    for ii in range(2, m + 1):
        i = ii - 1
        k = i
        p = d_b[d_o + (i - 1)]
        for j in range(ii, n + 1):
            if d_b[d_o + (j - 1)] < p:
                k = j
                p = d_b[d_o + (j - 1)]
        else:
            j = max(ii, n + 1)
        if k != i:
            d_b[d_o + (k - 1)] = d_b[d_o + (i - 1)]
            d_b[d_o + (i - 1)] = p
            p = z_b[z_o + (i - 1)]
            z_b[z_o + (i - 1)] = z_b[z_o + (k - 1)]
            z_b[z_o + (k - 1)] = p
    return 0
from .._err import gsl_error
