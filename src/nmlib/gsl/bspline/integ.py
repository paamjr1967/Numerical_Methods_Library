"""Translated from bspline/integ.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_bspline_calc_integ(a, b, c, result, w):
    if c.size != w.ncontrol:
        gsl_error('c vector does not match workspace', 19)
        return 19
    else:
        bint = gsl_vector_subvector(w.work, 0, w.ncontrol)
        status = gsl_bspline_basis_integ(a, b, bint.vector, w)
        if status:
            return status
        gsl_blas_ddot(c, bint.vector, result)
        return 0

def gsl_bspline_basis_integ(a, b, bint, w):
    if bint.size != w.ncontrol:
        gsl_error('bint vector does not match workspace', 19)
        return 19
    else:
        order = w.spline_order
        ncontrol = w.ncontrol
        ngl = order // 2 + 1
        m = ngl + 1 >> 1
        N1 = gsl_matrix_column(w.dB, 0)
        N2 = gsl_matrix_column(w.dB, 1)
        ustart = 0
        istart = [0]
        gsl_vector_set_zero(bint)
        if a == b:
            return 0
        lower = a if a < b else b
        upper = a if a > b else b
        gltable = gsl_integration_glfixed_table_alloc(ngl)
        if gltable is None:
            gsl_error('failed to initialize Gauss-Legendre quadrature points', 5)
            return 5
        if ngl & 1:
            ustart = 1
            for nu in range(ncontrol + order - 1 & 18446744073709551615):
                t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] if w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] > lower else lower
                t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] if w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] < upper else upper
                if t1 > t0:
                    A = 0.5 * (t1 - t0)
                    B = t0 + A
                    w0 = A * gltable.w[0][gltable.w[1]]
                    gsl_bspline_basis(B, N1.vector, (istart, 0), w)
                    for i in range(order):
                        Ni = N1.vector.data[0][N1.vector.data[1] + i * N1.vector.stride]
                        ptr = gsl_vector_ptr(bint, istart[0] + i)
                        ptr[0][ptr[1]] += w0 * Ni
        for nu in range(ncontrol + order - 1 & 18446744073709551615):
            t0 = w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] if w.knots.data[0][w.knots.data[1] + nu * w.knots.stride] > lower else lower
            t1 = w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] if w.knots.data[0][w.knots.data[1] + (nu + 1) * w.knots.stride] < upper else upper
            if t1 > t0:
                A = 0.5 * (t1 - t0)
                B = t0 + A
                for u in range(ustart, m):
                    Ax = A * gltable.x[0][gltable.x[1] + u]
                    wu = A * gltable.w[0][gltable.w[1] + u]
                    gsl_bspline_basis(B + Ax, N1.vector, (istart, 0), w)
                    gsl_bspline_basis(B - Ax, N2.vector, (istart, 0), w)
                    for i in range(order):
                        N1i = N1.vector.data[0][N1.vector.data[1] + i * N1.vector.stride]
                        N2i = N2.vector.data[0][N2.vector.data[1] + i * N2.vector.stride]
                        ptr = gsl_vector_ptr(bint, istart[0] + i)
                        ptr[0][ptr[1]] += wu * (N1i + N2i)
        if b < a:
            gsl_vector_scale(bint, -1.0)
        gsl_integration_glfixed_table_free(gltable)
        return 0
from ..blas.blas import gsl_blas_ddot
from ..bspline.eval import gsl_bspline_basis
from .._err import gsl_error
from ..integration.glfixed import gsl_integration_glfixed_table_alloc, gsl_integration_glfixed_table_free
from ..matrix.rowcol import gsl_matrix_column
from ..vector.vector import gsl_vector_get, gsl_vector_ptr
from ..vector.oper import gsl_vector_scale
from ..vector.init import gsl_vector_set_zero
from ..vector.subvector import gsl_vector_subvector
