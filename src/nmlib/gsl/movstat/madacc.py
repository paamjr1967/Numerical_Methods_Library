"""Translated from movstat/madacc.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cptr, _imod, _pn, _ps
from .._types import gsl_movstat_accum

class ringbuf(_Struct):
    __slots__ = ('array', 'head', 'tail', 'size')

    def __init__(self, array=None, head=0, tail=0, size=0):
        self.array = array
        self.head = head
        self.tail = tail
        self.size = size

    def copy(self):
        return ringbuf(self.array, self.head, self.tail, self.size)

class madacc_state_t(_Struct):
    __slots__ = ('n', 'medacc', 'median_state', 'rbuf', 'work')

    def __init__(self, n=0, medacc=None, median_state=None, rbuf=None, work=None):
        self.n = n
        self.medacc = medacc
        self.median_state = median_state
        self.rbuf = rbuf
        self.work = work

    def copy(self):
        return madacc_state_t(self.n, self.medacc, self.median_state, self.rbuf, self.work)

def ringbuf_size(n):
    size = 0
    size += 24
    size += n * 8
    return size

def ringbuf_init(n, b):
    b.array = _pn(_cptr(b, 24), 8, 0.0)
    b.head = -1
    b.tail = 0
    b.size = n
    return 0

def ringbuf_empty(b):
    b.head = -1
    b.tail = 0
    return 0

def ringbuf_is_empty(b):
    return b.head == -1

def ringbuf_is_full(b):
    return 1 if b.head == 0 and b.tail == b.size - 1 or b.head == b.tail + 1 else 0

def ringbuf_insert(x, b):
    if b.head == -1:
        b.head = 0
        b.tail = 0
    elif b.head == 0:
        b.head = b.size - 1
        if b.tail == b.head and b.size > 1:
            b.tail -= 1
    else:
        b.head -= 1
        if b.tail == b.head:
            if b.tail == 0:
                b.tail = b.size - 1
            else:
                b.tail -= 1
    b.array[0][b.array[1] + b.head] = x
    return 0

def ringbuf_pop_back(b):
    if ringbuf_is_empty(b) or b.tail < 0:
        gsl_error('buffer is empty', 19)
        return 19
    else:
        if b.head == b.tail:
            b.head = -1
            b.tail = -1
        elif b.tail == 0:
            b.tail = b.size - 1
        else:
            b.tail -= 1
        return 0

def ringbuf_peek(i, b):
    if ringbuf_is_empty(b):
        gsl_error('buffer is empty', 19)
        return 19.0
    else:
        return b.array[0][b.array[1] + _imod(b.head + i, b.size)]

def ringbuf_peek_front(b):
    if ringbuf_is_empty(b):
        gsl_error('buffer is empty', 19)
        return 19.0
    else:
        return b.array[0][b.array[1] + b.head]

def ringbuf_peek_back(b):
    if ringbuf_is_empty(b) or b.tail < 0:
        gsl_error('buffer is empty', 19)
        return 19.0
    else:
        return b.array[0][b.array[1] + b.tail]

def ringbuf_copy(dest, b):
    dest_b, dest_o = dest or _N
    if ringbuf_is_empty(b) or b.tail < 0:
        return 0
    else:
        n = ringbuf_n(b)
        for i in range(n):
            dest_b[dest_o + i] = b.array[0][b.array[1] + _imod(b.head + i, b.size)]
        return n & 18446744073709551615

def ringbuf_n(b):
    n = b.size - b.head + b.tail + 1 if b.head > b.tail else b.tail - b.head + 1
    return n

def madacc_size(n):
    size = 0
    acc = gsl_movstat_accum_median
    size += 40
    size += acc.size(n)
    size += ringbuf_size(n)
    size += n * 8
    return size

def madacc_init(n, vstate):
    state = _ps(vstate, madacc_state_t)
    state.n = n
    state.medacc = gsl_movstat_accum_median
    state.median_state = _cptr(vstate, 40)
    state.rbuf = _ps(_cptr(state.median_state, state.medacc.size(n)), ringbuf)
    state.work = _pn(_cptr(state.rbuf, ringbuf_size(n)), 8, 0.0)
    state.medacc.init(n, state.median_state)
    ringbuf_init(n, state.rbuf)
    return 0

def madacc_insert(x, vstate):
    state = _ps(vstate, madacc_state_t)
    state.medacc.insert(x, state.median_state)
    ringbuf_insert(x, state.rbuf)
    return 0

def madacc_delete(vstate):
    state = _ps(vstate, madacc_state_t)
    if not ringbuf_is_empty(state.rbuf):
        ringbuf_pop_back(state.rbuf)
    return 0

def madacc_medmad(params, result, vstate):
    result_b, result_o = result or _N
    state = _ps(vstate, madacc_state_t)
    if ringbuf_is_empty(state.rbuf):
        gsl_error('no samples yet added to workspace', 4)
        return 4
    else:
        scale = (_t1 := _pn(params, 8, 0.0))[0][_t1[1]]
        n = ringbuf_n(state.rbuf)
        median = [0.0]
        status = state.medacc.get(None, (median, 0), state.median_state)
        if status:
            return status
        for i in range(n):
            xi = state.rbuf.array[0][state.rbuf.array[1] + _imod(state.rbuf.head + i, state.rbuf.size)]
            state.work[0][state.work[1] + i] = abs(xi - median[0])
        mad = gsl_stats_median(state.work, 1, n)
        result_b[result_o] = median[0]
        result_b[result_o + 1] = scale * mad
        return 0
mad_accum_type = gsl_movstat_accum(madacc_size, madacc_init, madacc_insert, None, madacc_medmad)
gsl_movstat_accum_mad = mad_accum_type
from .._err import gsl_error
from ..movstat.medacc import gsl_movstat_accum_median
from ..statistics.median import gsl_stats_median
