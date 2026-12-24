"""Translated from eigen/hermv.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _hypot, _isnan, _sqrt
from .._types import gsl_eigen_hermv_workspace

def chop_small_elements(N, d, sd):
    d_b, d_o = d or _N
    sd_b, sd_o = sd or _N
    d_i = d_b[d_o]
    for i in range(N - 1 & 18446744073709551615):
        sd_i = sd_b[sd_o + i]
        d_ip1 = d_b[d_o + (i + 1)]
        if abs(sd_i) < 2.220446049250313e-16 * (abs(d_i) + abs(d_ip1)):
            sd_b[sd_o + i] = 0.0
        d_i = d_ip1

def create_givens(a, b, c, s):
    if b == 0.0:
        c[0][c[1]] = 1.0
        s[0][s[1]] = 0.0
    elif abs(b) > abs(a):
        t = -a / b if b else _fdiv(-a, b)
        s1 = _fdiv(1.0, _sqrt(1.0 + t * t))
        s[0][s[1]] = s1
        c[0][c[1]] = s1 * t
    else:
        t = -b / a if a else _fdiv(-b, a)
        c1 = _fdiv(1.0, _sqrt(1.0 + t * t))
        c[0][c[1]] = c1
        s[0][s[1]] = c1 * t

def trailing_eigenvalue(n, d, sd):
    d_b, d_o = d or _N
    ta = d_b[d_o + (n - 2)]
    tb = d_b[d_o + (n - 1)]
    tab = sd[0][sd[1] + (n - 2)]
    dt = (ta - tb) / 2.0
    if dt > 0.0:
        mu = tb - tab * _fdiv(tab, dt + _hypot(dt, tab))
    elif dt == 0.0:
        mu = tb - abs(tab)
    else:
        mu = tb + tab * _fdiv(tab, -dt + _hypot(dt, tab))
    return mu

def qrstep(n, d, sd, gc, gs):
    d_b, d_o = d or _N
    sd_b, sd_o = sd or _N
    gc_b, gc_o = gc or _N
    gs_b, gs_o = gs or _N
    mu = trailing_eigenvalue(n, d, sd)
    if 2.220446049250313e-16 * abs(mu) > abs(d_b[d_o]) + abs(sd_b[sd_o]):
        mu = 0.0
    x = d_b[d_o] - mu
    z = sd_b[sd_o]
    ak = 0.0
    bk = 0.0
    zk = 0.0
    ap = d_b[d_o]
    bp = sd_b[sd_o]
    aq = d_b[d_o + 1]
    if n == 2:
        c = [0.0]
        s = [0.0]
        create_givens(x, z, (c, 0), (s, 0))
        if gc is not None:
            gc_b[gc_o] = c[0]
        if gs is not None:
            gs_b[gs_o] = s[0]
        ap1 = c[0] * (c[0] * ap - s[0] * bp) + s[0] * (s[0] * aq - c[0] * bp)
        bp1 = c[0] * (s[0] * ap + c[0] * bp) - s[0] * (s[0] * bp + c[0] * aq)
        aq1 = s[0] * (s[0] * ap + c[0] * bp) + c[0] * (s[0] * bp + c[0] * aq)
        ak = ap1
        bk = bp1
        ap = aq1
        d_b[d_o] = ak
        sd_b[sd_o] = bk
        d_b[d_o + 1] = ap
        return
    bq = sd_b[sd_o + 1]
    for k in range(n - 1 & 18446744073709551615):
        c = [0.0]
        s = [0.0]
        create_givens(x, z, (c, 0), (s, 0))
        if gc is not None:
            gc_b[gc_o + k] = c[0]
        if gs is not None:
            gs_b[gs_o + k] = s[0]
        bk1 = c[0] * bk - s[0] * zk
        ap1 = c[0] * (c[0] * ap - s[0] * bp) + s[0] * (s[0] * aq - c[0] * bp)
        bp1 = c[0] * (s[0] * ap + c[0] * bp) - s[0] * (s[0] * bp + c[0] * aq)
        zp1 = -s[0] * bq
        aq1 = s[0] * (s[0] * ap + c[0] * bp) + c[0] * (s[0] * bp + c[0] * aq)
        bq1 = c[0] * bq
        ak = ap1
        bk = bp1
        zk = zp1
        ap = aq1
        bp = bq1
        if k < n - 2 & 18446744073709551615:
            aq = d_b[d_o + (k + 2)]
        if k < n - 3 & 18446744073709551615:
            bq = sd_b[sd_o + (k + 2)]
        d_b[d_o + k] = ak
        if k > 0:
            sd_b[sd_o + (k - 1)] = bk1
        if k < n - 2 & 18446744073709551615:
            sd_b[sd_o + (k + 1)] = bp
        x = bk
        z = zk
    else:
        k = max(0, n - 1 & 18446744073709551615)
    d_b[d_o + k] = ap
    sd_b[sd_o + (k - 1)] = bk

def gsl_eigen_hermv_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_hermv_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.d = ([0.0] * n, 0)
    if w.d is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    w.sd = ([0.0] * n, 0)
    if w.sd is None:
        gsl_error('failed to allocate space for subdiagonal', 8)
        return None
    w.tau = ([0.0] * (2 * n), 0)
    if w.tau is None:
        gsl_error('failed to allocate space for tau', 8)
        return None
    w.gc = ([0.0] * n, 0)
    if w.gc is None:
        gsl_error('failed to allocate space for cosines', 8)
        return None
    w.gs = ([0.0] * n, 0)
    if w.gs is None:
        gsl_error('failed to allocate space for sines', 8)
        return None
    w.size = n
    return w

def gsl_eigen_hermv_free(w):
    if not w is not None:
        return

def gsl_eigen_hermv(A, eval, evec, w):
    if A.size1 != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif eval.size != A.size1:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif evec.size1 != A.size1 or evec.size2 != A.size1:
        gsl_error('eigenvector matrix must match matrix size', 19)
        return 19
    else:
        N = A.size1
        d = w.d
        sd = w.sd
        sd_b, sd_o = sd or _N
        if N == 1:
            A00 = gsl_matrix_complex_get(A, 0, 0)
            gsl_vector_set(eval, 0, A00[0])
            gsl_matrix_complex_set(evec, 0, 0, gsl_complex_rect(1.0, 0.0))
            return 0
        d_vec = gsl_vector_view_array(d, N)
        sd_vec = gsl_vector_view_array(sd, N - 1 & 18446744073709551615)
        tau_vec = gsl_vector_complex_view_array(w.tau, N - 1 & 18446744073709551615)
        gsl_linalg_hermtd_decomp(A, tau_vec.vector)
        gsl_linalg_hermtd_unpack(A, tau_vec.vector, evec, d_vec.vector, sd_vec.vector)
        chop_small_elements(N, d, sd)
        b = N - 1 & 18446744073709551615
        while b > 0:
            if sd_b[sd_o + (b - 1)] == 0.0 or _isnan(sd_b[sd_o + (b - 1)]):
                b = b - 1 & 18446744073709551615
                continue
            a = b - 1 & 18446744073709551615
            while a > 0:
                if sd_b[sd_o + (a - 1)] == 0.0:
                    break
                a = a - 1 & 18446744073709551615
            n_block = b - a + 1 & 18446744073709551615
            d_block = (d[0], d[1] + a)
            sd_block = (sd_b, sd_o + a)
            gc = w.gc
            gc_b, gc_o = gc or _N
            gs = w.gs
            gs_b, gs_o = gs or _N
            qrstep(n_block, d_block, sd_block, gc, gs)
            for i in range(n_block - 1 & 18446744073709551615):
                c = gc_b[gc_o + i]
                s = gs_b[gs_o + i]
                for k in range(N):
                    qki = gsl_matrix_complex_get(evec, k, a + i)
                    qkj = gsl_matrix_complex_get(evec, k, a + i + 1)
                    x1 = gsl_complex_mul_real(qki, c)
                    y1 = gsl_complex_mul_real(qkj, -s)
                    x2 = gsl_complex_mul_real(qki, s)
                    y2 = gsl_complex_mul_real(qkj, c)
                    qqki = gsl_complex_add(x1, y1)
                    qqkj = gsl_complex_add(x2, y2)
                    gsl_matrix_complex_set(evec, k, a + i, qqki)
                    gsl_matrix_complex_set(evec, k, a + i + 1, qqkj)
            chop_small_elements(n_block, d_block, sd_block)
        d_vec = gsl_vector_view_array(d, N)
        gsl_vector_memcpy(eval, d_vec.vector)
        return 0
from ..complex.math import gsl_complex_add, gsl_complex_mul_real
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..linalg.hermtd import gsl_linalg_hermtd_decomp, gsl_linalg_hermtd_unpack
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_set
from ..vector.view import gsl_vector_complex_view_array, gsl_vector_view_array
from ..vector.copy import gsl_vector_memcpy
from ..vector.vector import gsl_vector_set
