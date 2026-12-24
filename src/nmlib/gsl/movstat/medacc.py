"""Translated from movstat/medacc.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
Copyright (c) 2011 ashelly.myopenid.com under <http://www.opensource.org/licenses/mit-license>
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _cptr, _idiv, _imod, _pn, _ps
from .._types import gsl_movstat_accum

class medacc_state_t(_Struct):
    __slots__ = ('n', 'idx', 'ct', 'data', 'pos', 'heap')

    def __init__(self, n=0, idx=0, ct=0, data=None, pos=None, heap=None):
        self.n = n
        self.idx = idx
        self.ct = ct
        self.data = data
        self.pos = pos
        self.heap = heap

    def copy(self):
        return medacc_state_t(self.n, self.idx, self.ct, self.data, self.pos, self.heap)

def medacc_size(n):
    size = 0
    size += 40
    size += n * 8
    size += 2 * n * 4
    return size

def medacc_init(n, vstate):
    state = _ps(vstate, medacc_state_t)
    k = n
    state.n = n
    state.ct = 0
    state.idx = 0
    state.data = _pn(_cptr(vstate, 40), 8, 0.0)
    state.pos = _pn(_cptr(state.data, n * 8), 4, 0)
    state.heap = (state.pos[0], state.pos[1] + n + n // 2)
    while (k := (k - 1)) + 1:
        state.pos[0][state.pos[1] + k] = _idiv(k + 1, 2) * (-1 if k & 1 else 1)
        state.heap[0][state.heap[1] + state.pos[0][state.pos[1] + k]] = k
    return 0

def medacc_insert(x, vstate):
    state = _ps(vstate, medacc_state_t)
    isNew = state.ct < state.n
    p = state.pos[0][state.pos[1] + state.idx]
    old = state.data[0][state.data[1] + state.idx]
    state.data[0][state.data[1] + state.idx] = x
    state.idx = _imod(state.idx + 1, state.n)
    state.ct += isNew
    if p > 0:
        if not isNew and old < x:
            minSortDown(state, p * 2)
        elif minSortUp(state, p):
            maxSortDown(state, -1)
    elif p < 0:
        if not isNew and x < old:
            maxSortDown(state, p * 2)
        elif maxSortUp(state, p):
            minSortDown(state, 1)
    else:
        if _idiv(state.ct, 2):
            maxSortDown(state, -1)
        if _idiv(state.ct - 1, 2):
            minSortDown(state, 1)
    return 0

def medacc_delete(vstate):
    state = _ps(vstate, medacc_state_t)
    if state.ct > 0:
        p = state.pos[0][state.pos[1] + _imod(state.idx - state.ct + state.n, state.n)]
        if p > 0:
            mmexchange(state, p, _idiv(state.ct - 1, 2))
            state.ct -= 1
            minSortDown(state, 2 * p)
        elif p < 0:
            mmexchange(state, p, _idiv(state.ct, 2))
            state.ct -= 1
            maxSortDown(state, 2 * p)
    return 0

def medacc_get(params, result, vstate):
    state = _ps(vstate, medacc_state_t)
    median = state.data[0][state.data[1] + state.heap[0][state.heap[1]]]
    if state.ct & 1 == 0:
        median = (median + state.data[0][state.data[1] + state.heap[0][state.heap[1] + -1]]) / 2.0
    result[0][result[1]] = median
    return 0

def mmless(state, i, j):
    return state.data[0][state.data[1] + state.heap[0][state.heap[1] + i]] < state.data[0][state.data[1] + state.heap[0][state.heap[1] + j]]

def mmexchange(state, i, j):
    t = state.heap[0][state.heap[1] + i]
    state.heap[0][state.heap[1] + i] = state.heap[0][state.heap[1] + j]
    state.heap[0][state.heap[1] + j] = t
    state.pos[0][state.pos[1] + state.heap[0][state.heap[1] + i]] = i
    state.pos[0][state.pos[1] + state.heap[0][state.heap[1] + j]] = j
    return 1

def mmCmpExch(state, i, j):
    return 1 if mmless(state, i, j) and mmexchange(state, i, j) else 0

def minSortDown(state, i):
    while i <= _idiv(state.ct - 1, 2):
        if (i > 1 and i < _idiv(state.ct - 1, 2)) and mmless(state, i + 1, i):
            i += 1
        if not mmCmpExch(state, i, _idiv(i, 2)):
            break
        i *= 2

def maxSortDown(state, i):
    while i >= -_idiv(state.ct, 2):
        if (i < -1 and i > -_idiv(state.ct, 2)) and mmless(state, i, i - 1):
            i -= 1
        if not mmCmpExch(state, _idiv(i, 2), i):
            break
        i *= 2

def minSortUp(state, i):
    while i > 0 and mmCmpExch(state, i, _idiv(i, 2)):
        i = _idiv(i, 2)
    return i == 0

def maxSortUp(state, i):
    while i < 0 and mmCmpExch(state, _idiv(i, 2), i):
        i = _idiv(i, 2)
    return i == 0
median_accum_type = gsl_movstat_accum(medacc_size, medacc_init, medacc_insert, None, medacc_get)
gsl_movstat_accum_median = median_accum_type
