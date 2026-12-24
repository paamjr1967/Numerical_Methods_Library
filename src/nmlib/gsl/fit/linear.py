"""Translated from fit/linear.c of the GNU Scientific Library 2.9.
Copyright (C) 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt

def gsl_fit_linear(x, xstride, y, ystride, n, c0, c1, cov_00, cov_01, cov_11, sumsq):
    x_b, x_o = x or _N
    y_b, y_o = y or _N
    m_x = 0.0
    m_y = 0.0
    m_dx2 = 0.0
    m_dxdy = 0.0
    for i in range(n):
        m_x += _fdiv(x_b[x_o + i * xstride] - m_x, i + 1.0)
        m_y += _fdiv(y_b[y_o + i * ystride] - m_y, i + 1.0)
    for i in range(n):
        dx = x_b[x_o + i * xstride] - m_x
        dy = y_b[y_o + i * ystride] - m_y
        m_dx2 += _fdiv(dx * dx - m_dx2, i + 1.0)
        m_dxdy += _fdiv(dx * dy - m_dxdy, i + 1.0)
    s2 = 0.0
    d2 = 0.0
    b = m_dxdy / m_dx2 if m_dx2 else _fdiv(m_dxdy, m_dx2)
    a = m_y - m_x * b
    c0[0][c0[1]] = a
    c1[0][c1[1]] = b
    for i in range(n):
        dx = x_b[x_o + i * xstride] - m_x
        dy = y_b[y_o + i * ystride] - m_y
        d = dy - b * dx
        d2 += d * d
    s2 = _fdiv(d2, n - 2.0)
    cov_00[0][cov_00[1]] = s2 * (1.0 / n if n else _fdiv(1.0, n)) * (1.0 + (m_x * m_x / m_dx2 if m_dx2 else _fdiv(m_x * m_x, m_dx2)))
    cov_11[0][cov_11[1]] = _fdiv(s2 * 1.0, n * m_dx2)
    cov_01[0][cov_01[1]] = _fdiv(s2 * -m_x, n * m_dx2)
    sumsq[0][sumsq[1]] = d2
    return 0

def gsl_fit_wlinear(x, xstride, w, wstride, y, ystride, n, c0, c1, cov_00, cov_01, cov_11, chisq):
    x_b, x_o = x or _N
    w_b, w_o = w or _N
    y_b, y_o = y or _N
    W = 0.0
    wm_x = 0.0
    wm_y = 0.0
    wm_dx2 = 0.0
    wm_dxdy = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            W += wi
            wm_x += (x_b[x_o + i * xstride] - wm_x) * (wi / W if W else _fdiv(wi, W))
            wm_y += (y_b[y_o + i * ystride] - wm_y) * (wi / W if W else _fdiv(wi, W))
    W = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            dx = x_b[x_o + i * xstride] - wm_x
            dy = y_b[y_o + i * ystride] - wm_y
            W += wi
            wm_dx2 += (dx * dx - wm_dx2) * (wi / W if W else _fdiv(wi, W))
            wm_dxdy += (dx * dy - wm_dxdy) * (wi / W if W else _fdiv(wi, W))
    d2 = 0.0
    b = wm_dxdy / wm_dx2 if wm_dx2 else _fdiv(wm_dxdy, wm_dx2)
    a = wm_y - wm_x * b
    c0[0][c0[1]] = a
    c1[0][c1[1]] = b
    cov_00[0][cov_00[1]] = (1.0 / W if W else _fdiv(1.0, W)) * (1.0 + (wm_x * wm_x / wm_dx2 if wm_dx2 else _fdiv(wm_x * wm_x, wm_dx2)))
    cov_11[0][cov_11[1]] = _fdiv(1.0, W * wm_dx2)
    cov_01[0][cov_01[1]] = _fdiv(-wm_x, W * wm_dx2)
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            dx = x_b[x_o + i * xstride] - wm_x
            dy = y_b[y_o + i * ystride] - wm_y
            d = dy - b * dx
            d2 += wi * d * d
    chisq[0][chisq[1]] = d2
    return 0

def gsl_fit_linear_est(x, c0, c1, cov00, cov01, cov11, y, y_err):
    y[0][y[1]] = c0 + c1 * x
    y_err[0][y_err[1]] = _sqrt(cov00 + x * (2.0 * cov01 + cov11 * x))
    return 0

def gsl_fit_mul(x, xstride, y, ystride, n, c1, cov_11, sumsq):
    x_b, x_o = x or _N
    y_b, y_o = y or _N
    m_x = 0.0
    m_y = 0.0
    m_dx2 = 0.0
    m_dxdy = 0.0
    for i in range(n):
        m_x += _fdiv(x_b[x_o + i * xstride] - m_x, i + 1.0)
        m_y += _fdiv(y_b[y_o + i * ystride] - m_y, i + 1.0)
    for i in range(n):
        dx = x_b[x_o + i * xstride] - m_x
        dy = y_b[y_o + i * ystride] - m_y
        m_dx2 += _fdiv(dx * dx - m_dx2, i + 1.0)
        m_dxdy += _fdiv(dx * dy - m_dxdy, i + 1.0)
    s2 = 0.0
    d2 = 0.0
    b = _fdiv(m_x * m_y + m_dxdy, m_x * m_x + m_dx2)
    c1[0][c1[1]] = b
    for i in range(n):
        dx = x_b[x_o + i * xstride] - m_x
        dy = y_b[y_o + i * ystride] - m_y
        d = m_y - b * m_x + dy - b * dx
        d2 += d * d
    s2 = _fdiv(d2, n - 1.0)
    cov_11[0][cov_11[1]] = _fdiv(s2 * 1.0, n * (m_x * m_x + m_dx2))
    sumsq[0][sumsq[1]] = d2
    return 0

def gsl_fit_wmul(x, xstride, w, wstride, y, ystride, n, c1, cov_11, chisq):
    x_b, x_o = x or _N
    w_b, w_o = w or _N
    y_b, y_o = y or _N
    W = 0.0
    wm_x = 0.0
    wm_y = 0.0
    wm_dx2 = 0.0
    wm_dxdy = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            W += wi
            wm_x += (x_b[x_o + i * xstride] - wm_x) * (wi / W if W else _fdiv(wi, W))
            wm_y += (y_b[y_o + i * ystride] - wm_y) * (wi / W if W else _fdiv(wi, W))
    W = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            dx = x_b[x_o + i * xstride] - wm_x
            dy = y_b[y_o + i * ystride] - wm_y
            W += wi
            wm_dx2 += (dx * dx - wm_dx2) * (wi / W if W else _fdiv(wi, W))
            wm_dxdy += (dx * dy - wm_dxdy) * (wi / W if W else _fdiv(wi, W))
    d2 = 0.0
    b = _fdiv(wm_x * wm_y + wm_dxdy, wm_x * wm_x + wm_dx2)
    c1[0][c1[1]] = b
    cov_11[0][cov_11[1]] = _fdiv(1.0, W * (wm_x * wm_x + wm_dx2))
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            dx = x_b[x_o + i * xstride] - wm_x
            dy = y_b[y_o + i * ystride] - wm_y
            d = wm_y - b * wm_x + (dy - b * dx)
            d2 += wi * d * d
    chisq[0][chisq[1]] = d2
    return 0

def gsl_fit_mul_est(x, c1, cov11, y, y_err):
    y[0][y[1]] = c1 * x
    y_err[0][y_err[1]] = _sqrt(cov11) * abs(x)
    return 0
