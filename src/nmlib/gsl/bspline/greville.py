"""Translated from bspline/greville.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007, 2008, 2009 Patrick Alken
Copyright (C) 2008, 2011 Rhys Ulerich
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import _gsl_matrix_view, _gsl_vector_view

def bspline_augment(tau, w):
    b1 = tau.data[0][tau.data[1] + 0 * tau.stride]
    bn = tau.data[0][tau.data[1] + (w.nbreak - 1 & 18446744073709551615) * tau.stride]
    for i in range(w.spline_order):
        gsl_vector_set(w.knots, i, b1)
    for i in range(1, w.nbreak - 1 & 18446744073709551615):
        gsl_vector_set(w.knots, w.spline_order - 1 + i & 18446744073709551615, tau.data[0][tau.data[1] + i * tau.stride])
    for i in range(w.ncontrol, w.ncontrol + w.spline_order):
        gsl_vector_set(w.knots, i, bn)

def gsl_bspline_greville_abscissa(i, w):
    stride = w.knots.stride
    km1 = w.spline_order - 1 & 18446744073709551615
    data = (w.knots.data[0], w.knots.data[1] + (i + 1) * stride)
    if km1 == 0:
        km1 = 2
        data = (data[0], data[1] + -stride)
    return gsl_stats_mean(data, stride, km1)

def gsl_bspline_init_greville(abscissae, w, abserr):
    if w.spline_order < 2:
        gsl_error('spline order must be at least 2', 4)
        return 4
    elif abscissae.size < 2:
        gsl_error('abscissae->size must be at least 2', 4)
        return 4
    elif w.nbreak != abscissae.size - w.spline_order + 2 & 18446744073709551615:
        gsl_error('w->nbreak must equal abscissae->size - spline_order + 2', 4)
        return 4
    if w.nbreak == 2:
        s = gsl_bspline_init_uniform(abscissae.data[0][abscissae.data[1] + 0 * abscissae.stride], abscissae.data[0][abscissae.data[1] + (abscissae.size - 1 & 18446744073709551615) * abscissae.stride], w)
    else:
        A = _gsl_matrix_view()
        tau = _gsl_vector_view()
        b = _gsl_vector_view()
        x = _gsl_vector_view()
        r = _gsl_vector_view()
        km2 = w.spline_order - 2 & 18446744073709551615
        M = abscissae.size - 2 & 18446744073709551615
        N = w.nbreak - 2 & 18446744073709551615
        invkm1 = _fdiv(1.0, w.spline_order - 1 & 18446744073709551615)
        storage = ([0.0] * (M * N + 2 * N + 2 * M), 0)
        if storage is None:
            gsl_error('failed to allocate working storage', 8)
            return 8
        A = gsl_matrix_view_array(storage, M, N)
        tau = gsl_vector_view_array((storage[0], storage[1] + M * N), N)
        b = gsl_vector_view_array((storage[0], storage[1] + M * N + N), M)
        x = gsl_vector_view_array((storage[0], storage[1] + M * N + N + M), N)
        r = gsl_vector_view_array((storage[0], storage[1] + M * N + N + M + N), M)
        for j in range(N):
            for i in range(km2 + 1):
                gsl_matrix_set(A.matrix, i + j, j, invkm1)
        for i in range(M):
            gsl_vector_set(b.vector, i, abscissae.data[0][abscissae.data[1] + (i + 1) * abscissae.stride])
        for i in range(km2):
            v = gsl_vector_ptr(b.vector, i)
            v[0][v[1]] -= (1.0 - (i + 1) * invkm1) * abscissae.data[0][abscissae.data[1] + 0 * abscissae.stride]
        for i in range(km2):
            v = gsl_vector_ptr(b.vector, M - km2 + i & 18446744073709551615)
            v[0][v[1]] -= (i + 1) * invkm1 * abscissae.data[0][abscissae.data[1] + (abscissae.size - 1 & 18446744073709551615) * abscissae.stride]
        s = 1 if gsl_linalg_QR_decomp(A.matrix, tau.vector) or gsl_linalg_QR_lssolve(A.matrix, tau.vector, b.vector, x.vector, r.vector) else 0
        if s:
            return s
        x = gsl_vector_view_array_with_stride(((_t1 := gsl_vector_ptr(x.vector, 0))[0], _t1[1] + -x.vector.stride), x.vector.stride, x.vector.size + 2)
        gsl_vector_set(x.vector, 0, abscissae.data[0][abscissae.data[1] + 0 * abscissae.stride])
        gsl_vector_set(x.vector, x.vector.size - 1 & 18446744073709551615, abscissae.data[0][abscissae.data[1] + (abscissae.size - 1 & 18446744073709551615) * abscissae.stride])
        bspline_augment(x.vector, w)
    if not s and abserr is not None:
        abserr[0][abserr[1]] = 0.0
        for i in range(1, abscissae.size - 1 & 18446744073709551615):
            abserr[0][abserr[1]] += abs(gsl_bspline_greville_abscissa(i, w) - abscissae.data[0][abscissae.data[1] + i * abscissae.stride])
    return s
from ..bspline.bspline import gsl_bspline_init_uniform
from .._err import gsl_error
from ..linalg.qr import gsl_linalg_QR_decomp, gsl_linalg_QR_lssolve
from ..matrix.matrix import gsl_matrix_set
from ..matrix.view import gsl_matrix_view_array
from ..statistics.mean import gsl_stats_mean
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.view import gsl_vector_view_array, gsl_vector_view_array_with_stride
