"""Translated from bspline/bspline.c of the GNU Scientific Library 2.9.
Copyright (C) 2006-2020 Patrick Alken
Copyright (C) 2008 Rhys Ulerich
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_bspline_workspace

def bspline_augment(tau, w):
    b1 = tau.data[0][tau.data[1] + 0 * tau.stride]
    bn = tau.data[0][tau.data[1] + (w.nbreak - 1 & 18446744073709551615) * tau.stride]
    for i in range(w.spline_order):
        gsl_vector_set(w.knots, i, b1)
    for i in range(1, w.nbreak - 1 & 18446744073709551615):
        gsl_vector_set(w.knots, w.spline_order - 1 + i & 18446744073709551615, tau.data[0][tau.data[1] + i * tau.stride])
    for i in range(w.ncontrol, w.ncontrol + w.spline_order):
        gsl_vector_set(w.knots, i, bn)

def gsl_bspline_alloc(spline_order, nbreak):
    if spline_order == 0:
        gsl_error('spline order must be at least 1', 4)
        return None
    if nbreak < 2:
        gsl_error('nbreak must be at least 2', 4)
        return None
    w = gsl_bspline_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.spline_order = spline_order
    w.nbreak = nbreak
    w.ncontrol = w.nbreak + spline_order - 2 & 18446744073709551615
    w.icache = 0
    w.knots = gsl_vector_alloc(w.ncontrol + spline_order)
    if w.knots is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for knots vector', 8)
        return None
    w.deltal = gsl_vector_alloc(spline_order)
    if w.deltal is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for deltal vector', 8)
        return None
    w.deltar = gsl_vector_alloc(spline_order)
    if w.deltar is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for deltar vector', 8)
        return None
    w.B = gsl_vector_alloc(spline_order)
    if w.B is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for temporary spline vector', 8)
        return None
    w.XTX = gsl_matrix_alloc(w.ncontrol, spline_order)
    if w.XTX is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for XTX matrix', 8)
        return None
    w.R = gsl_matrix_alloc(w.ncontrol, w.ncontrol)
    if w.R is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for R matrix', 8)
        return None
    w.work = gsl_vector_alloc(3 * w.ncontrol)
    if w.work is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for work array', 8)
        return None
    w.A = gsl_matrix_alloc(spline_order, spline_order)
    if w.A is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for derivative work matrix', 8)
        return None
    w.dB = gsl_matrix_alloc(spline_order, 2 * (spline_order + 1))
    if w.dB is None:
        gsl_bspline_free(w)
        gsl_error('failed to allocate space for temporary derivative matrix', 8)
        return None
    return w

def gsl_bspline_alloc_ncontrol(spline_order, ncontrol):
    if ncontrol < spline_order:
        gsl_error('ncontrol must be at least spline_order', 4)
        return None
    else:
        nbreak = ncontrol - spline_order + 2 & 18446744073709551615
        return gsl_bspline_alloc(spline_order, nbreak)

def gsl_bspline_free(w):
    if w.knots is not None:
        gsl_vector_free(w.knots)
    if w.deltal is not None:
        gsl_vector_free(w.deltal)
    if w.deltar is not None:
        gsl_vector_free(w.deltar)
    if w.B is not None:
        gsl_vector_free(w.B)
    if w.XTX is not None:
        gsl_matrix_free(w.XTX)
    if w.R is not None:
        gsl_matrix_free(w.R)
    if w.work is not None:
        gsl_vector_free(w.work)
    if w.A is not None:
        gsl_matrix_free(w.A)
    if w.dB is not None:
        gsl_matrix_free(w.dB)

def gsl_bspline_ncontrol(w):
    return w.ncontrol

def gsl_bspline_order(w):
    return w.spline_order

def gsl_bspline_nbreak(w):
    return w.nbreak

def gsl_bspline_breakpoint(i, w):
    if i >= w.nbreak:
        gsl_error('invalid breakpoint index', 1)
        return 0.0
    else:
        j = i + w.spline_order - 1 & 18446744073709551615
        return w.knots.data[0][w.knots.data[1] + j * w.knots.stride]

def gsl_bspline_init_augment(tau, w):
    if tau.size != w.nbreak:
        gsl_error('tau vector size does not match workspace', 19)
        return 19
    else:
        b1 = tau.data[0][tau.data[1] + 0 * tau.stride]
        bn = tau.data[0][tau.data[1] + (w.nbreak - 1 & 18446744073709551615) * tau.stride]
        for i in range(1, w.nbreak):
            if tau.data[0][tau.data[1] + i * tau.stride] < tau.data[0][tau.data[1] + (i - 1 & 18446744073709551615) * tau.stride]:
                gsl_error('tau must be non-decreasing', 4)
                return 4
        if not b1 < bn:
            gsl_error('first and last element of tau must differ', 4)
            return 4
        bspline_augment(tau, w)
        return 0

def gsl_bspline_init_uniform(a, b, w):
    delta = _fdiv(b - a, w.nbreak - 1.0)
    for i in range(w.spline_order):
        gsl_vector_set(w.knots, i, a)
    x = a + delta
    for i in range(w.nbreak - 2 & 18446744073709551615):
        gsl_vector_set(w.knots, w.spline_order + i, x)
        x += delta
    for i in range(w.ncontrol, w.ncontrol + w.spline_order):
        gsl_vector_set(w.knots, i, b)
    return 0

def gsl_bspline_init_periodic(a, b, w):
    spline_order = float(w.spline_order)
    denom = float(w.ncontrol) - spline_order + 1.0
    i = 0
    while i < w.knots.size:
        di = float(i)
        ui = (di - spline_order + 1.0) / denom if denom else _fdiv(di - spline_order + 1.0, denom)
        ti = (b - a) * ui + a
        gsl_vector_set(w.knots, i, ti)
        i += 1
    return 0

def gsl_bspline_init(t, w):
    if t.size != w.knots.size:
        gsl_error('t vector size does not match workspace', 19)
        return 19
    else:
        for i in range(1, t.size):
            if t.data[0][t.data[1] + i * t.stride] < t.data[0][t.data[1] + (i - 1 & 18446744073709551615) * t.stride]:
                gsl_error('t must be non-decreasing', 4)
                return 4
        if not t.data[0][t.data[1] + (w.spline_order - 1 & 18446744073709551615) * t.stride] < t.data[0][t.data[1] + w.ncontrol * t.stride]:
            gsl_error('t[k-1] must be less than t[n], the interval is empty', 4)
            return 4
        gsl_vector_memcpy(w.knots, t)
        return 0

def gsl_bspline_proj_rhs(F, y, w):
    if y.size != w.ncontrol:
        gsl_error('size of y vector must match number of control points', 19)
        return 19
    else:
        k = gsl_bspline_order(w)
        m = k + 1 >> 1
        gltable = gsl_integration_glfixed_table_alloc(k)
        N1 = gsl_matrix_column(w.dB, 0)
        N2 = gsl_matrix_column(w.dB, 1)
        ustart = 0
        istart = [0]
        gsl_vector_set_zero(y)
        if k & 1:
            ustart = 1
            nu = 0
            while nu < w.knots.size - 1 & 18446744073709551615:
                t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride]
                t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride]
                if t1 > t0:
                    A = 0.5 * (t1 - t0)
                    B = t0 + A
                    w0 = A * gltable.w[0][gltable.w[1]]
                    f0 = F.function(B, F.params)
                    gsl_bspline_basis(B, N1.vector, (istart, 0), w)
                    for i in range(k):
                        Ni = N1.vector.data[0][N1.vector.data[1] + i * N1.vector.stride]
                        yi = gsl_vector_ptr(y, istart[0] + i)
                        yi[0][yi[1]] += w0 * f0 * Ni
                nu += 1
        nu = 0
        while nu < w.knots.size - 1 & 18446744073709551615:
            t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride]
            t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride]
            if t1 > t0:
                A = 0.5 * (t1 - t0)
                B = t0 + A
                for u in range(ustart, m):
                    Ax = A * gltable.x[0][gltable.x[1] + u]
                    wu = A * gltable.w[0][gltable.w[1] + u]
                    gsl_bspline_basis(B + Ax, N1.vector, (istart, 0), w)
                    gsl_bspline_basis(B - Ax, N2.vector, (istart, 0), w)
                    fp = F.function(B + Ax, F.params)
                    fm = F.function(B - Ax, F.params)
                    for i in range(k):
                        N1i = N1.vector.data[0][N1.vector.data[1] + i * N1.vector.stride]
                        N2i = N2.vector.data[0][N2.vector.data[1] + i * N2.vector.stride]
                        yi = gsl_vector_ptr(y, istart[0] + i)
                        yi[0][yi[1]] += wu * (fp * N1i + fm * N2i)
            nu += 1
        gsl_integration_glfixed_table_free(gltable)
        return 0
from ..bspline.eval import gsl_bspline_basis
from .._err import gsl_error
from ..integration.glfixed import gsl_integration_glfixed_table_alloc, gsl_integration_glfixed_table_free
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.rowcol import gsl_matrix_column
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
