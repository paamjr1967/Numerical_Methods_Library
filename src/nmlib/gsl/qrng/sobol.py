"""Translated from qrng/sobol.c of the GNU Scientific Library 2.9.
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _i32, _idiv, _imod, _ps
from .._types import gsl_qrng_type

class sobol_state_t(_Struct):
    __slots__ = ('sequence_count', 'last_denominator_inv', 'last_numerator_vec', 'v_direction')

    def __init__(self, sequence_count=0, last_denominator_inv=0.0, last_numerator_vec=None, v_direction=None):
        self.sequence_count = sequence_count
        self.last_denominator_inv = last_denominator_inv
        self.last_numerator_vec = [0] * 40 if last_numerator_vec is None else last_numerator_vec
        self.v_direction = [0] * 1200 if v_direction is None else v_direction

    def copy(self):
        return sobol_state_t(self.sequence_count, self.last_denominator_inv, list(self.last_numerator_vec), list(self.v_direction))
primitive_polynomials = [1, 3, 7, 11, 13, 19, 25, 37, 59, 47, 61, 55, 41, 67, 97, 91, 109, 103, 115, 131, 193, 137, 145, 143, 241, 157, 185, 167, 229, 171, 213, 191, 253, 203, 211, 239, 247, 285, 369, 299]
degree_table = [0, 1, 2, 3, 3, 4, 4, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 8, 8, 8]
v_init = [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 3, 1, 3, 1, 3, 3, 1, 3, 1, 3, 1, 3, 1, 1, 3, 1, 3, 1, 3, 1, 3, 3, 1, 3, 1, 3, 1, 3, 1, 1, 3, 1, 3, 1, 3, 1, 3, 0, 0, 0, 7, 5, 1, 3, 3, 7, 5, 5, 7, 7, 1, 3, 3, 7, 5, 1, 1, 5, 3, 3, 1, 7, 5, 1, 3, 3, 7, 5, 1, 1, 5, 7, 7, 5, 1, 3, 3, 0, 0, 0, 0, 0, 1, 7, 9, 13, 11, 1, 3, 7, 9, 5, 13, 13, 11, 3, 15, 5, 3, 15, 7, 9, 13, 9, 1, 11, 7, 5, 15, 1, 15, 11, 5, 3, 1, 7, 9, 0, 0, 0, 0, 0, 0, 0, 9, 3, 27, 15, 29, 21, 23, 19, 11, 25, 7, 13, 17, 1, 25, 29, 3, 31, 11, 5, 23, 27, 19, 21, 5, 1, 17, 13, 7, 15, 9, 31, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 37, 33, 7, 5, 11, 39, 63, 27, 17, 15, 23, 29, 3, 21, 13, 31, 25, 9, 49, 33, 19, 29, 11, 19, 27, 15, 25, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 13, 33, 115, 41, 79, 17, 29, 119, 75, 73, 105, 7, 59, 65, 21, 3, 113, 61, 89, 45, 107, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 23, 39]

def sobol_state_size(dimension):
    return 4976

def sobol_init(state, dimension):
    s_state = _ps(state, sobol_state_t)
    if dimension < 1 or dimension > 40:
        return 4
    for k in range(30):
        s_state.v_direction[40 * k] = 1
    for i_dim in range(1, dimension):
        poly_index = _i32(i_dim)
        degree_i = degree_table[poly_index]
        includ = [0] * 8
        p_i = primitive_polynomials[poly_index]
        for k in range(degree_i - 1, 0 - 1, -1):
            includ[k] = _imod(p_i, 2) == 1
            p_i = _idiv(p_i, 2)
        for j in range(degree_i):
            s_state.v_direction[40 * j + i_dim] = v_init[40 * j + i_dim]
        for j in range(degree_i, 30):
            newv = s_state.v_direction[40 * (j - degree_i) + i_dim]
            ell = 1
            for k in range(degree_i):
                ell *= 2
                if includ[k]:
                    newv = newv ^ ell * s_state.v_direction[40 * (j - k - 1) + i_dim]
            s_state.v_direction[40 * j + i_dim] = newv
    ell = 1
    for j in range(28, 0 - 1, -1):
        ell *= 2
        for i_dim in range(dimension):
            s_state.v_direction[40 * j + i_dim] *= ell
    s_state.last_denominator_inv = _fdiv(1.0, 2.0 * ell)
    s_state.sequence_count = 0
    for i_dim in range(dimension):
        s_state.last_numerator_vec[i_dim] = 0
    return 0

def sobol_get(state, dimension, v):
    v_b, v_o = v or _N
    s_state = _ps(state, sobol_state_t)
    ell = 0
    c = _i32(s_state.sequence_count)
    while True:
        ell += 1
        if _imod(c, 2) == 1:
            c = _idiv(c, 2)
        else:
            break
    if ell > 30:
        return 5
    for i_dimension in range(dimension):
        direction_i = s_state.v_direction[40 * (ell - 1) + i_dimension]
        old_numerator_i = s_state.last_numerator_vec[i_dimension]
        new_numerator_i = old_numerator_i ^ direction_i
        s_state.last_numerator_vec[i_dimension] = new_numerator_i
        v_b[v_o + i_dimension] = new_numerator_i * s_state.last_denominator_inv
    s_state.sequence_count = s_state.sequence_count + 1 & 4294967295
    return 0
sobol_type = gsl_qrng_type('sobol', 40, sobol_state_size, sobol_init, sobol_get)
gsl_qrng_sobol = sobol_type
