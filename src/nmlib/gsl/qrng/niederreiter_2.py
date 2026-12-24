"""Translated from qrng/niederreiter-2.c of the GNU Scientific Library 2.9.
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _i32, _idiv, _imod, _ps
from .._types import gsl_qrng_type

class nied2_state_t(_Struct):
    __slots__ = ('sequence_count', 'cj', 'nextq')

    def __init__(self, sequence_count=0, cj=None, nextq=None):
        self.sequence_count = sequence_count
        self.cj = [0] * 372 if cj is None else cj
        self.nextq = [0] * 12 if nextq is None else nextq

    def copy(self):
        return nied2_state_t(self.sequence_count, list(self.cj), list(self.nextq))
_nied2_get_recip = 4.656612873077393e-10
primitive_poly = [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1]
poly_degree = [0, 1, 1, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5]

def nied2_state_size(dimension):
    return 1540

def poly_multiply(pa, pa_degree, pb, pb_degree, pc, pc_degree):
    pa_b, pa_o = pa or _N
    pb_b, pb_o = pb or _N
    pc_b, pc_o = pc or _N
    pt = [0] * 51
    pt_degree = pa_degree + pb_degree
    for k in range(pt_degree + 1):
        term = 0
        for j in range(k + 1):
            conv_term = _imod(pa_b[pa_o + (k - j)] * pb_b[pb_o + j], 2)
            term = _imod(term + conv_term, 2)
        pt[k] = term
    for k in range(pt_degree + 1):
        pc_b[pc_o + k] = pt[k]
    for k in range(pt_degree + 1, 50 + 1):
        pc_b[pc_o + k] = 0
    pc_degree[0][pc_degree[1]] = pt_degree

def calculate_v(px, px_degree, pb, pb_degree, v, maxv):
    pb_b, pb_o = pb or _N
    v_b, v_o = v or _N
    nonzero_element = 1
    arbitrary_element = 1
    ph = [0] * 51
    bigm = pb_degree[0][pb_degree[1]]
    for k in range(50 + 1):
        ph[k] = pb_b[pb_o + k]
    poly_multiply(px, px_degree, pb, pb_degree[0][pb_degree[1]], pb, pb_degree)
    m = pb_degree[0][pb_degree[1]]
    kj = bigm
    for r in range(kj):
        v_b[v_o + r] = 0
    v_b[v_o + kj] = 1
    if kj >= bigm:
        for r in range(kj + 1, m):
            v_b[v_o + r] = arbitrary_element
    else:
        term = _imod(0 + ph[kj], 2)
        for r in range(kj + 1, bigm):
            v_b[v_o + r] = arbitrary_element
            term = _imod(term + _imod(ph[r] * v_b[v_o + r], 2), 2)
        v_b[v_o + bigm] = _imod(nonzero_element + term, 2)
        for r in range(bigm + 1, m):
            v_b[v_o + r] = arbitrary_element
    for r in range(maxv - m + 1):
        term = 0
        for k in range(m):
            term = _imod(term + _imod(pb_b[pb_o + k] * v_b[v_o + (r + k)], 2), 2)
        v_b[v_o + (r + m)] = term

def calculate_cj(ns, dimension):
    ci = [0] * 961
    v = [0] * 82
    for i_dim in range(dimension):
        poly_index = _i32(i_dim + 1)
        u = 0
        pb = [0] * 51
        px = [0] * 51
        px_degree = poly_degree[poly_index]
        pb_degree = [0]
        for k in range(px_degree + 1):
            px[k] = primitive_poly[6 * poly_index + k]
            pb[k] = 0
        else:
            k = max(0, px_degree + 1)
        while k < 51:
            px[k] = 0
            pb[k] = 0
            k += 1
        pb[0] = 1
        for j in range(31):
            if u == 0:
                calculate_v((px, 0), px_degree, (pb, 0), (pb_degree, 0), (v, 0), 81)
            for r in range(31):
                ci[31 * r + j] = v[r + u]
            u += 1
            if u == px_degree:
                u = 0
        for r in range(31):
            term = 0
            for j in range(31):
                term = 2 * term + ci[31 * r + j]
            ns.cj[12 * r + i_dim] = term

def nied2_init(state, dimension):
    n_state = _ps(state, nied2_state_t)
    if dimension < 1 or dimension > 12:
        return 4
    calculate_cj(n_state, dimension)
    for i_dim in range(dimension):
        n_state.nextq[i_dim] = 0
    n_state.sequence_count = 0
    return 0

def nied2_get(state, dimension, v):
    v_b, v_o = v or _N
    n_state = _ps(state, nied2_state_t)
    for i_dim in range(dimension):
        v_b[v_o + i_dim] = n_state.nextq[i_dim] * _nied2_get_recip
    r = 0
    c = _i32(n_state.sequence_count)
    while True:
        if _imod(c, 2) == 1:
            r += 1
            c = _idiv(c, 2)
        else:
            break
    if r >= 31:
        return 5
    for i_dim in range(dimension):
        n_state.nextq[i_dim] = n_state.nextq[i_dim] ^ n_state.cj[12 * r + i_dim]
    n_state.sequence_count = n_state.sequence_count + 1 & 4294967295
    return 0
nied2_type = gsl_qrng_type('niederreiter-base-2', 12, nied2_state_size, nied2_init, nied2_get)
gsl_qrng_niederreiter_2 = nied2_type
