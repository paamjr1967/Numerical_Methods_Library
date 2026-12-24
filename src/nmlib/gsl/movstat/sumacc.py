"""Translated from movstat/sumacc.c of the GNU Scientific Library 2.9.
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

class sumacc_state_t(_Struct):
    __slots__ = ('sum', 'rbuf')

    def __init__(self, sum=0.0, rbuf=None):
        self.sum = sum
        self.rbuf = rbuf

    def copy(self):
        return sumacc_state_t(self.sum, self.rbuf)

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

def sumacc_size(n):
    size = 0
    size += 16
    size += ringbuf_size(n)
    return size

def sumacc_init(n, vstate):
    state = _ps(vstate, sumacc_state_t)
    state.sum = 0.0
    state.rbuf = _ps(_cptr(vstate, 16), ringbuf)
    ringbuf_init(n, state.rbuf)
    return 0

def sumacc_insert(x, vstate):
    state = _ps(vstate, sumacc_state_t)
    if ringbuf_is_full(state.rbuf):
        state.sum -= ringbuf_peek_back(state.rbuf)
    state.sum += x
    ringbuf_insert(x, state.rbuf)
    return 0

def sumacc_delete(vstate):
    state = _ps(vstate, sumacc_state_t)
    if not ringbuf_is_empty(state.rbuf):
        state.sum -= ringbuf_peek_back(state.rbuf)
        ringbuf_pop_back(state.rbuf)
    return 0

def sumacc_get(params, result, vstate):
    state = _ps(vstate, sumacc_state_t)
    result[0][result[1]] = state.sum
    return 0
sum_accum_type = gsl_movstat_accum(sumacc_size, sumacc_init, sumacc_insert, sumacc_delete, sumacc_get)
gsl_movstat_accum_sum = sum_accum_type
from .._err import gsl_error
