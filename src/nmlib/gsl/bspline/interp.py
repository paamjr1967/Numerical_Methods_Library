"""Translated from bspline/interp.c of the GNU Scientific Library 2.9.
Copyright (C) 2022 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_view

def gsl_bspline_init_interp(x, w):
    n = x.size
    if n != w.ncontrol:
        gsl_error('x length must be equal to ncontrol', 19)
        return 19
    else:
        x0 = x.data[0][x.data[1] + 0 * x.stride]
        x1 = x.data[0][x.data[1] + (n - 1 & 18446744073709551615) * x.stride]
        k = w.spline_order
        for i in range(k):
            gsl_vector_set(w.knots, i, x0)
            gsl_vector_set(w.knots, n + k - i - 1 & 18446744073709551615, x1)
        if k == 1:
            for i in range(n - 1 & 18446744073709551615):
                xi = x.data[0][x.data[1] + i * x.stride]
                xip1 = x.data[0][x.data[1] + (i + 1) * x.stride]
                if xip1 < xi:
                    gsl_error('x must be non-decreasing', 4)
                    return 4
                gsl_vector_set(w.knots, i + 1, 0.5 * (xip1 + xi))
        else:
            for i in range(n - k & 18446744073709551615):
                v = gsl_vector_const_subvector(x, i + 1, k - 1 & 18446744073709551615)
                mean = gsl_stats_mean(v.vector.data, v.vector.stride, k - 1 & 18446744073709551615)
                gsl_vector_set(w.knots, i + k, mean)
        return 0

def gsl_bspline_init_hermite(nderiv, x, w):
    n = x.size
    nknots = w.knots.size
    if w.spline_order != 2 * nderiv + 2:
        gsl_error('spline_order must be 2*nderiv+2', 1)
        return 1
    elif nknots != (nderiv + 1) * (n + 2):
        gsl_error('nknots must equal (nderiv+1)(n+2)', 19)
        return 19
    else:
        idx = 0
        x_i = x.data[0][x.data[1] + 0 * x.stride]
        for j in range(nderiv + 1):
            gsl_vector_set(w.knots, (idx := (idx + 1)) - 1, x_i)
        for i in range(n):
            x_i = x.data[0][x.data[1] + i * x.stride]
            for j in range(nderiv + 1):
                gsl_vector_set(w.knots, (idx := (idx + 1)) - 1, x_i)
        x_i = x.data[0][x.data[1] + (n - 1 & 18446744073709551615) * x.stride]
        for j in range(nderiv + 1):
            gsl_vector_set(w.knots, (idx := (idx + 1)) - 1, x_i)
        return 0

def gsl_bspline_col_interp(tau, XB, w):
    N = w.ncontrol
    p = w.spline_order - 1 & 18446744073709551615
    if tau.size != N:
        gsl_error('tau vector must be length ncontrol', 19)
        return 19
    elif XB.size1 != N:
        gsl_error('number of rows in XB must match ncontrol', 19)
        return 19
    elif XB.size2 != 3 * p + 1:
        gsl_error('number of columns in XB must be 3*(k-1) + 1', 19)
        return 19
    else:
        gsl_matrix_set_zero(XB)
        for i in range(N):
            taui = tau.data[0][tau.data[1] + i * tau.stride]
            v = _gsl_vector_view()
            istart = [0]
            flag = [0]
            idx = gsl_bspline_find_interval(taui, (flag, 0), w)
            if flag[0] != 0:
                gsl_error('elements of tau must be inside knot interval', 4)
                return 4
            j = idx - p & 18446744073709551615
            if i >= j:
                ptr = gsl_matrix_ptr(XB, j, 2 * p + i - j & 18446744073709551615)
            else:
                gsl_error('runtime error - most likely invalid knot vector', -1)
                return -1
            if XB.tda > 1:
                v = gsl_vector_view_array_with_stride(ptr, XB.tda - 1 & 18446744073709551615, w.spline_order)
            else:
                v = gsl_vector_view_array(ptr, w.spline_order)
            status = gsl_bspline_basis(taui, v.vector, (istart, 0), w)
            if status:
                return status
        return 0

def gsl_bspline_interp_chermite(x, y, dy, c, w):
    n = x.size
    if n != y.size:
        gsl_error('x vector does not match y', 19)
        return 19
    elif n != dy.size:
        gsl_error('x vector does not match dy', 19)
        return 19
    elif c.size != 2 * n:
        gsl_error('coefficient vector has wrong size', 19)
        return 19
    elif w.spline_order != 4:
        gsl_error('spline_order must be 4', 1)
        return 1
    else:
        xprev = x.data[0][x.data[1] + 0 * x.stride]
        for i in range(n):
            x_i = x.data[0][x.data[1] + i * x.stride]
            y_i = y.data[0][y.data[1] + i * y.stride]
            dy_i = dy.data[0][dy.data[1] + i * dy.stride]
            c0 = gsl_vector_ptr(c, 2 * i)
            c1 = gsl_vector_ptr(c, 2 * i + 1)
            c0[0][c0[1]] = y_i - (x_i - xprev) / 3.0 * dy_i
            c1[0][c1[1]] = y_i
            if i < n - 1 & 18446744073709551615:
                xnext = x.data[0][x.data[1] + (i + 1) * x.stride]
                c1[0][c1[1]] += (xnext - x_i) / 3.0 * dy_i
            xprev = x_i
        return 0
from ..bspline.eval import gsl_bspline_basis
from ..bspline.inline import gsl_bspline_find_interval
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.init import gsl_matrix_set_zero
from ..statistics.mean import gsl_stats_mean
from ..vector.subvector import gsl_vector_const_subvector
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.view import gsl_vector_view_array, gsl_vector_view_array_with_stride
