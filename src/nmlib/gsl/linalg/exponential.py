"""Translated from linalg/exponential.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2002, 2007 Gerard Jungman, Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ceil, _exp, _fdiv, _i32, _int, _log, _sarr

class moler_vanloan_optimal_suggestion(_Struct):
    __slots__ = ('k', 'j')

    def __init__(self, k=0, j=0):
        self.k = k
        self.j = j

    def copy(self):
        return moler_vanloan_optimal_suggestion(self.k, self.j)
mvl_tab = [*_sarr([moler_vanloan_optimal_suggestion(5, 1), moler_vanloan_optimal_suggestion(5, 4), moler_vanloan_optimal_suggestion(7, 5), moler_vanloan_optimal_suggestion(9, 7), moler_vanloan_optimal_suggestion(10, 10), moler_vanloan_optimal_suggestion(8, 14)]), *_sarr([moler_vanloan_optimal_suggestion(2, 1), moler_vanloan_optimal_suggestion(4, 0), moler_vanloan_optimal_suggestion(7, 1), moler_vanloan_optimal_suggestion(6, 5), moler_vanloan_optimal_suggestion(5, 9), moler_vanloan_optimal_suggestion(7, 11)]), *_sarr([moler_vanloan_optimal_suggestion(1, 0), moler_vanloan_optimal_suggestion(3, 0), moler_vanloan_optimal_suggestion(5, 1), moler_vanloan_optimal_suggestion(4, 5), moler_vanloan_optimal_suggestion(4, 8), moler_vanloan_optimal_suggestion(2, 11)])]

def sup_norm(A):
    min_ = [0.0]
    max_ = [0.0]
    gsl_matrix_minmax(A, (min_, 0), (max_, 0))
    return abs(min_[0]) if abs(min_[0]) > abs(max_[0]) else abs(max_[0])

def obtain_suggestion(A, mode):
    mode_prec = mode & 7
    norm_A = sup_norm(A)
    if norm_A < 0.01:
        return mvl_tab[6 * mode_prec]
    elif norm_A < 0.1:
        return mvl_tab[6 * mode_prec + 1]
    elif norm_A < 1.0:
        return mvl_tab[6 * mode_prec + 2]
    elif norm_A < 10.0:
        return mvl_tab[6 * mode_prec + 3]
    elif norm_A < 100.0:
        return mvl_tab[6 * mode_prec + 4]
    elif norm_A < 1000.0:
        return mvl_tab[6 * mode_prec + 5]
    else:
        extra = _log(1.01 * norm_A / 1000.0) / 0.6931471805599453
        extra_i = _i32(_int(_ceil(extra)) & 4294967295)
        s = mvl_tab[6 * mode + 5].copy()
        s.j += extra_i
        return s

def matrix_exp_series(B, eB, number_of_terms):
    temp = gsl_matrix_calloc(B.size1, B.size2)
    gsl_matrix_memcpy(eB, B)
    gsl_matrix_scale(eB, 1.0 / number_of_terms if number_of_terms else _fdiv(1.0, number_of_terms))
    gsl_matrix_add_diagonal(eB, 1.0)
    for count in range(number_of_terms - 1, 1 - 1, -1):
        gsl_blas_dgemm(111, 111, 1.0, B, eB, 0.0, temp)
        gsl_matrix_scale(temp, 1.0 / count if count else _fdiv(1.0, count))
        gsl_matrix_add_diagonal(temp, 1.0)
        gsl_matrix_memcpy(eB, temp)
    gsl_matrix_free(temp)

def gsl_linalg_exponential_ss(A, eA, mode):
    if A.size1 != A.size2:
        gsl_error('cannot exponentiate a non-square matrix', 20)
        return 20
    elif A.size1 != eA.size1 or A.size2 != eA.size2:
        gsl_error('exponential of matrix must have same dimension as matrix', 19)
        return 19
    else:
        sugg = obtain_suggestion(A, mode)
        divisor = _exp(0.6931471805599453 * sugg.j)
        reduced_A = gsl_matrix_alloc(A.size1, A.size2)
        gsl_matrix_memcpy(reduced_A, A)
        gsl_matrix_scale(reduced_A, 1.0 / divisor if divisor else _fdiv(1.0, divisor))
        matrix_exp_series(reduced_A, eA, sugg.k)
        i = 0
        while i < sugg.j:
            gsl_blas_dgemm(111, 111, 1.0, eA, eA, 0.0, reduced_A)
            gsl_matrix_memcpy(eA, reduced_A)
            i += 1
        gsl_matrix_free(reduced_A)
        return 0
from ..blas.blas import gsl_blas_dgemm
from .._err import gsl_error
from ..matrix.oper import gsl_matrix_add_diagonal, gsl_matrix_scale
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_calloc, gsl_matrix_free
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.minmax import gsl_matrix_minmax
