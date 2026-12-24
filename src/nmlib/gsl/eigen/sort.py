"""Translated from eigen/sort.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2006, 2007 Gerard Jungman, Patrick Alken
Author:  G. Jungman, Modified: B. Gough.
GNU General Public License, version 3 or later.
"""
from .._rt import _inf

def complex_less(a, b):
    return a[1] < b[1] if gsl_fcmp(a[0], b[0], 2.220446049250313e-16) == 0 else a[0] < b[0]

def gsl_eigen_symmv_sort(eval, evec, sort_type):
    if eval.size != evec.size2:
        gsl_error('eigenvalues must match columns of eigenvector matrix', 19)
        return 19
    else:
        N = eval.size
        for i in range(N - 1 & 18446744073709551615):
            k = i
            ek = eval.data[0][eval.data[1] + i * eval.stride]
            for j in range(i + 1, N):
                ej = eval.data[0][eval.data[1] + j * eval.stride]
                if sort_type == 0:
                    test = ej < ek
                elif sort_type == 1:
                    test = ej > ek
                elif sort_type == 2:
                    test = abs(ej) < abs(ek)
                elif sort_type == 3:
                    test = abs(ej) > abs(ek)
                else:
                    gsl_error('unrecognized sort type', 4)
                    return 4
                if test:
                    k = j
                    ek = ej
            if k != i:
                gsl_vector_swap_elements(eval, i, k)
                gsl_matrix_swap_columns(evec, i, k)
        return 0

def gsl_eigen_hermv_sort(eval, evec, sort_type):
    if evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
    elif eval.size != evec.size1:
        gsl_error('eigenvalues must match eigenvector matrix', 19)
        return 19
    else:
        N = eval.size
        for i in range(N - 1 & 18446744073709551615):
            k = i
            ek = eval.data[0][eval.data[1] + i * eval.stride]
            for j in range(i + 1, N):
                ej = eval.data[0][eval.data[1] + j * eval.stride]
                if sort_type == 0:
                    test = ej < ek
                elif sort_type == 1:
                    test = ej > ek
                elif sort_type == 2:
                    test = abs(ej) < abs(ek)
                elif sort_type == 3:
                    test = abs(ej) > abs(ek)
                else:
                    gsl_error('unrecognized sort type', 4)
                    return 4
                if test:
                    k = j
                    ek = ej
            if k != i:
                gsl_vector_swap_elements(eval, i, k)
                gsl_matrix_complex_swap_columns(evec, i, k)
        return 0

def gsl_eigen_nonsymmv_sort(eval, evec, sort_type):
    if evec is not None and evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
    elif evec is not None and eval.size != evec.size1:
        gsl_error('eigenvalues must match eigenvector matrix', 19)
        return 19
    else:
        N = eval.size
        for i in range(N - 1 & 18446744073709551615):
            k = i
            ek = gsl_vector_complex_get(eval, i)
            for j in range(i + 1, N):
                ej = gsl_vector_complex_get(eval, j)
                if sort_type == 2:
                    test = gsl_complex_abs(ej) < gsl_complex_abs(ek)
                elif sort_type == 3:
                    test = gsl_complex_abs(ej) > gsl_complex_abs(ek)
                elif sort_type == 0:
                    test = complex_less(ej, ek)
                elif sort_type == 1:
                    test = complex_less(ek, ej)
                else:
                    gsl_error('invalid sort type', 4)
                    return 4
                if test:
                    k = j
                    ek = list(ej)
            if k != i:
                gsl_vector_complex_swap_elements(eval, i, k)
                if evec is not None:
                    gsl_matrix_complex_swap_columns(evec, i, k)
        return 0

def gsl_eigen_gensymmv_sort(eval, evec, sort_type):
    s = gsl_eigen_symmv_sort(eval, evec, sort_type)
    return s

def gsl_eigen_genhermv_sort(eval, evec, sort_type):
    s = gsl_eigen_hermv_sort(eval, evec, sort_type)
    return s

def gsl_eigen_genv_sort(alpha, beta, evec, sort_type):
    if evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
    elif alpha.size != evec.size1 or beta.size != evec.size1:
        gsl_error('eigenvalues must match eigenvector matrix', 19)
        return 19
    else:
        N = alpha.size
        for i in range(N - 1 & 18446744073709551615):
            k = i
            ak = gsl_vector_complex_get(alpha, i)
            bk = beta.data[0][beta.data[1] + i * beta.stride]
            ek = [0.0, 0.0]
            if bk < 2.220446049250313e-16:
                ek[0] = _inf if (1 if ak[0] >= 0.0 else -1) else -_inf
                ek[1] = _inf if (1 if ak[1] >= 0.0 else -1) else -_inf
            else:
                ek[:] = gsl_complex_div_real(ak, bk)
            for j in range(i + 1, N):
                aj = gsl_vector_complex_get(alpha, j)
                bj = beta.data[0][beta.data[1] + j * beta.stride]
                ej = [0.0, 0.0]
                if bj < 2.220446049250313e-16:
                    ej[0] = _inf if (1 if aj[0] >= 0.0 else -1) else -_inf
                    ej[1] = _inf if (1 if aj[1] >= 0.0 else -1) else -_inf
                else:
                    ej[:] = gsl_complex_div_real(aj, bj)
                if sort_type == 2:
                    test = gsl_complex_abs(ej) < gsl_complex_abs(ek)
                elif sort_type == 3:
                    test = gsl_complex_abs(ej) > gsl_complex_abs(ek)
                else:
                    gsl_error('invalid sort type', 4)
                    return 4
                if test:
                    k = j
                    ek[:] = ej
            if k != i:
                gsl_vector_complex_swap_elements(alpha, i, k)
                gsl_vector_swap_elements(beta, i, k)
                gsl_matrix_complex_swap_columns(evec, i, k)
        return 0
from ..complex.math import gsl_complex_abs, gsl_complex_div_real
from .._err import gsl_error
from ..sys.fcmp import gsl_fcmp
from ..matrix.swap import gsl_matrix_complex_swap_columns, gsl_matrix_swap_columns
from ..vector.vector import gsl_vector_complex_get, gsl_vector_get
from ..vector.swap import gsl_vector_complex_swap_elements, gsl_vector_swap_elements
