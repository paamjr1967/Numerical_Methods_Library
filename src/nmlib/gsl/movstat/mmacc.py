"""Translated from movstat/mmacc.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cptr, _imod, _pn, _ps
from .._types import gsl_movstat_accum

class deque(_Struct):
    __slots__ = ('head', 'tail', 'size', 'array')

    def __init__(self, head=0, tail=0, size=0, array=None):
        self.head = head
        self.tail = tail
        self.size = size
        self.array = array

    def copy(self):
        return deque(self.head, self.tail, self.size, self.array)

class ringbuf(_Struct):
    __slots__ = ('array', 'head', 'tail', 'size')

    def __init__(self, array=None, head=0, tail=0, size=0):
        self.array = array
        self.head = head
        self.tail = tail
        self.size = size

    def copy(self):
        return ringbuf(self.array, self.head, self.tail, self.size)

class mmacc_state_t(_Struct):
    __slots__ = ('n', 'k', 'xprev', 'rbuf', 'minque', 'maxque')

    def __init__(self, n=0, k=0, xprev=0.0, rbuf=None, minque=None, maxque=None):
        self.n = n
        self.k = k
        self.xprev = xprev
        self.rbuf = rbuf
        self.minque = minque
        self.maxque = maxque

    def copy(self):
        return mmacc_state_t(self.n, self.k, self.xprev, self.rbuf, self.minque, self.maxque)

def deque_size(n):
    size = 0
    size += 24
    size += n * 4
    size = (size + 24 - 1 & 18446744073709551615) // 24 * 24
    return size

def deque_init(n, d):
    d.head = -1
    d.tail = 0
    d.size = n
    d.array = _pn(_cptr(d, 24), 4, 0)
    return 0

def deque_empty(d):
    d.head = -1
    d.tail = 0
    return 0

def deque_is_empty(d):
    return d.head == -1

def deque_is_full(d):
    return 1 if d.head == 0 and d.tail == d.size - 1 or d.head == d.tail + 1 else 0

def deque_push_front(x, d):
    if deque_is_full(d):
        gsl_error('deque is full', 16)
        return 16
    else:
        if d.head == -1:
            d.head = 0
            d.tail = 0
        elif d.head == 0:
            d.head = d.size - 1
        else:
            d.head -= 1
        d.array[0][d.array[1] + d.head] = x
        return 0

def deque_push_back(x, d):
    if deque_is_full(d):
        gsl_error('deque is full', 16)
        return 16
    else:
        if d.head == -1:
            d.head = 0
            d.tail = 0
        elif d.tail == d.size - 1:
            d.tail = 0
        else:
            d.tail += 1
        d.array[0][d.array[1] + d.tail] = x
        return 0

def deque_pop_front(d):
    if deque_is_empty(d):
        gsl_error('cannot pop element from empty queue', 16)
        return 16
    else:
        if d.head == d.tail:
            d.head = -1
            d.tail = -1
        elif d.head == d.size - 1:
            d.head = 0
        else:
            d.head += 1
        return 0

def deque_pop_back(d):
    if deque_is_empty(d):
        gsl_error('cannot pop element from empty queue', 16)
        return 16
    else:
        if d.head == d.tail:
            d.head = -1
            d.tail = -1
        elif d.tail == 0:
            d.tail = d.size - 1
        else:
            d.tail -= 1
        return 0

def deque_peek_front(d):
    if deque_is_empty(d):
        gsl_error('queue is empty', 19)
        return 19
    else:
        return d.array[0][d.array[1] + d.head]

def deque_peek_back(d):
    if deque_is_empty(d) or d.tail < 0:
        gsl_error('queue is empty', 19)
        return 19
    else:
        return d.array[0][d.array[1] + d.tail]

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

def mmacc_size(n):
    size = 0
    size += 48
    size += ringbuf_size(n)
    size += 2 * deque_size(n + 1)
    return size

def mmacc_init(n, vstate):
    state = _ps(vstate, mmacc_state_t)
    state.n = n
    state.k = 0
    state.xprev = 0.0
    state.rbuf = _ps(_cptr(vstate, 48), ringbuf)
    state.minque = _ps(_cptr(state.rbuf, ringbuf_size(n)), deque)
    state.maxque = _ps(_cptr(state.minque, deque_size(n + 1)), deque)
    ringbuf_init(n, state.rbuf)
    deque_init(n + 1, state.minque)
    deque_init(n + 1, state.maxque)
    return 0

def mmacc_insert(x, vstate):
    state = _ps(vstate, mmacc_state_t)
    if state.k == 0:
        ringbuf_insert(x, state.rbuf)
        head = state.rbuf.head
        deque_push_back(head, state.maxque)
        deque_push_back(head, state.minque)
    else:
        if x > state.xprev:
            deque_pop_back(state.maxque)
            while not deque_is_empty(state.maxque):
                if x <= state.rbuf.array[0][state.rbuf.array[1] + deque_peek_back(state.maxque)]:
                    break
                deque_pop_back(state.maxque)
        else:
            deque_pop_back(state.minque)
            while not deque_is_empty(state.minque):
                if x >= state.rbuf.array[0][state.rbuf.array[1] + deque_peek_back(state.minque)]:
                    break
                deque_pop_back(state.minque)
        tail = state.rbuf.tail
        ringbuf_insert(x, state.rbuf)
        head = state.rbuf.head
        deque_push_back(head, state.maxque)
        deque_push_back(head, state.minque)
        if state.k == state.n:
            if state.maxque.head != state.maxque.tail and tail == deque_peek_front(state.maxque):
                deque_pop_front(state.maxque)
            elif state.minque.head != state.minque.tail and tail == deque_peek_front(state.minque):
                deque_pop_front(state.minque)
    if state.k < state.n:
        state.k += 1
    state.xprev = x
    return 0

def mmacc_delete(vstate):
    state = _ps(vstate, mmacc_state_t)
    if state.k > 0:
        if state.rbuf.tail == deque_peek_front(state.maxque):
            deque_pop_front(state.maxque)
        elif state.rbuf.tail == deque_peek_front(state.minque):
            deque_pop_front(state.minque)
        ringbuf_pop_back(state.rbuf)
        state.k = state.k - 1 & 18446744073709551615
    return 0

def mmacc_min(params, result, vstate):
    state = _ps(vstate, mmacc_state_t)
    if state.k == 0:
        gsl_error('no samples yet added to workspace', 4)
        return 4
    else:
        result[0][result[1]] = state.rbuf.array[0][state.rbuf.array[1] + deque_peek_front(state.minque)]
        return 0

def mmacc_max(params, result, vstate):
    state = _ps(vstate, mmacc_state_t)
    if state.k == 0:
        gsl_error('no samples yet added to workspace', 4)
        return 4
    else:
        result[0][result[1]] = state.rbuf.array[0][state.rbuf.array[1] + deque_peek_front(state.maxque)]
        return 0

def mmacc_minmax(params, result, vstate):
    result_b, result_o = result or _N
    state = _ps(vstate, mmacc_state_t)
    if state.k == 0:
        gsl_error('no samples yet added to workspace', 4)
        return 4
    else:
        result_b[result_o] = state.rbuf.array[0][state.rbuf.array[1] + deque_peek_front(state.minque)]
        result_b[result_o + 1] = state.rbuf.array[0][state.rbuf.array[1] + deque_peek_front(state.maxque)]
        return 0
min_accum_type = gsl_movstat_accum(mmacc_size, mmacc_init, mmacc_insert, mmacc_delete, mmacc_min)
gsl_movstat_accum_min = min_accum_type
max_accum_type = gsl_movstat_accum(mmacc_size, mmacc_init, mmacc_insert, mmacc_delete, mmacc_max)
gsl_movstat_accum_max = max_accum_type
minmax_accum_type = gsl_movstat_accum(mmacc_size, mmacc_init, mmacc_insert, mmacc_delete, mmacc_minmax)
gsl_movstat_accum_minmax = minmax_accum_type
from .._err import gsl_error
