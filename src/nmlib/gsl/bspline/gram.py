"""Translated from bspline/gram.c of the GNU Scientific Library 2.9.
Copyright (C) 2018, 2019, 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_bspline_gram(nderiv, G, w):
    a = w.knots.data[0][w.knots.data[1] + 0 * w.knots.stride]
    b = w.knots.data[0][w.knots.data[1] + (w.knots.size - 1 & 18446744073709551615) * w.knots.stride]
    return gsl_bspline_gram_interval(a, b, nderiv, G, w)

def gsl_bspline_gram_interval(a, b, nderiv, G, w):
    ncontrol = w.ncontrol
    order = w.spline_order
    if b < a:
        gsl_error('b must be greater than a', 1)
        return 1
    elif G.size1 != ncontrol:
        gsl_error('first matrix dimension must equal ncontrol', 19)
        return 19
    elif G.size2 != order:
        gsl_error('second matrix dimension must equal spline order', 19)
        return 19
    elif nderiv >= order:
        gsl_matrix_set_zero(G)
        return 0
    else:
        ngl = order - nderiv & 18446744073709551615
        m = ngl + 1 >> 1
        N1 = gsl_matrix_submatrix(w.dB, 0, 0, order, nderiv + 1)
        N2 = gsl_matrix_submatrix(w.dB, 0, nderiv + 1, order, nderiv + 1)
        ustart = 0
        istart = [0]
        gsl_matrix_set_zero(G)
        if a == b:
            return 0
        gltable = gsl_integration_glfixed_table_alloc(ngl)
        if gltable is None:
            gsl_error('failed to initialize Gauss-Legendre quadrature points', 5)
            return 5
        if ngl & 1:
            ustart = 1
            for nu in range(ncontrol + order - 1 & 18446744073709551615):
                t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] if w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] > a else a
                t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] if w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] < b else b
                if t1 > t0:
                    A = 0.5 * (t1 - t0)
                    B = t0 + A
                    w0 = A * gltable.w[0][gltable.w[1]]
                    gsl_bspline_basis_deriv(B, nderiv, N1.matrix, (istart, 0), w)
                    for i in range(order):
                        Ni = N1.matrix.data[0][N1.matrix.data[1] + i * N1.matrix.tda + nderiv]
                        for j in range(i + 1):
                            Nj = N1.matrix.data[0][N1.matrix.data[1] + j * N1.matrix.tda + nderiv]
                            Gij = gsl_matrix_ptr(G, istart[0] + j, i - j & 18446744073709551615)
                            Gij[0][Gij[1]] += w0 * (Ni * Nj)
        for nu in range(ncontrol + order - 1 & 18446744073709551615):
            t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] if w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] > a else a
            t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] if w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] < b else b
            if t1 > t0:
                A = 0.5 * (t1 - t0)
                B = t0 + A
                for u in range(ustart, m):
                    Ax = A * gltable.x[0][gltable.x[1] + u]
                    wu = A * gltable.w[0][gltable.w[1] + u]
                    gsl_bspline_basis_deriv(B + Ax, nderiv, N1.matrix, (istart, 0), w)
                    gsl_bspline_basis_deriv(B - Ax, nderiv, N2.matrix, (istart, 0), w)
                    for i in range(order):
                        N1i = N1.matrix.data[0][N1.matrix.data[1] + i * N1.matrix.tda + nderiv]
                        N2i = N2.matrix.data[0][N2.matrix.data[1] + i * N2.matrix.tda + nderiv]
                        for j in range(i + 1):
                            N1j = N1.matrix.data[0][N1.matrix.data[1] + j * N1.matrix.tda + nderiv]
                            N2j = N2.matrix.data[0][N2.matrix.data[1] + j * N2.matrix.tda + nderiv]
                            Gij = gsl_matrix_ptr(G, istart[0] + j, i - j & 18446744073709551615)
                            Gij[0][Gij[1]] += wu * (N1i * N1j + N2i * N2j)
        gsl_integration_glfixed_table_free(gltable)
        return 0

def gsl_bspline_oprod(nderiv, x, A, w):
    ncontrol = w.ncontrol
    order = w.spline_order
    if A.size1 != ncontrol:
        gsl_error('first matrix dimension must equal ncontrol', 19)
        return 19
    elif A.size2 != order:
        gsl_error('second matrix dimension must equal spline order', 19)
        return 19
    elif nderiv >= order:
        gsl_matrix_set_zero(A)
        return 0
    else:
        N = gsl_matrix_const_column(w.dB, nderiv)
        istart = [0]
        gsl_matrix_set_zero(A)
        gsl_bspline_basis_deriv(x, nderiv, w.dB, (istart, 0), w)
        for i in range(order):
            Ni = N.vector.data[0][N.vector.data[1] + i * N.vector.stride]
            for j in range(i + 1):
                Nj = N.vector.data[0][N.vector.data[1] + j * N.vector.stride]
                gsl_matrix_set(A, istart[0] + j, i - j & 18446744073709551615, Ni * Nj)
        return 0
from ..bspline.eval import gsl_bspline_basis_deriv
from .._err import gsl_error
from ..integration.glfixed import gsl_integration_glfixed_table_alloc, gsl_integration_glfixed_table_free
from ..matrix.rowcol import gsl_matrix_const_column
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_zero
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get
