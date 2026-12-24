"""Translated from movstat/mvacc.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cptr, _fdiv, _imod, _pn, _ps, _sqrt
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

class mvacc_state_t(_Struct):
    __slots__ = ('n', 'k', 'mean', 'M2', 'rbuf')

    def __init__(self, n=0, k=0, mean=0.0, M2=0.0, rbuf=None):
        self.n = n
        self.k = k
        self.mean = mean
        self.M2 = M2
        self.rbuf = rbuf

    def copy(self):
        return mvacc_state_t(self.n, self.k, self.mean, self.M2, self.rbuf)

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

def mvacc_size(n):
    size = 0
    size += 40
    size += ringbuf_size(n)
    return size

def mvacc_init(n, vstate):
    state = _ps(vstate, mvacc_state_t)
    state.n = n
    state.k = 0
    state.mean = 0.0
    state.M2 = 0.0
    state.rbuf = _ps(_cptr(vstate, 40), ringbuf)
    ringbuf_init(n, state.rbuf)
    return 0

def mvacc_insert(x, vstate):
    state = _ps(vstate, mvacc_state_t)
    if ringbuf_is_full(state.rbuf):
        old = ringbuf_peek_back(state.rbuf)
        prev_mean = state.mean
        state.mean += _fdiv(x - old, float(state.n))
        state.M2 += (old - prev_mean + (x - state.mean)) * (x - old)
    else:
        delta = x - state.mean
        state.k += 1
        state.mean += _fdiv(delta, float(state.k))
        state.M2 += delta * (x - state.mean)
    ringbuf_insert(x, state.rbuf)
    return 0

def mvacc_delete(vstate):
    state = _ps(vstate, mvacc_state_t)
    if not ringbuf_is_empty(state.rbuf):
        if state.k > 1:
            old = ringbuf_peek_back(state.rbuf)
            prev_mean = state.mean
            delta = prev_mean - old
            state.mean += _fdiv(delta, state.k - 1.0)
            state.M2 -= delta * (state.mean - old)
        elif state.k == 1:
            state.mean = 0.0
            state.M2 = 0.0
        ringbuf_pop_back(state.rbuf)
        state.k = state.k - 1 & 18446744073709551615
    return 0

def mvacc_mean(params, result, vstate):
    state = _ps(vstate, mvacc_state_t)
    result[0][result[1]] = state.mean
    return 0

def mvacc_variance(params, result, vstate):
    state = _ps(vstate, mvacc_state_t)
    if state.k < 2:
        result[0][result[1]] = 0.0
    else:
        result[0][result[1]] = _fdiv(state.M2, state.k - 1.0)
    return 0

def mvacc_sd(params, result, vstate):
    variance = [0.0]
    status = mvacc_variance(params, (variance, 0), vstate)
    result[0][result[1]] = _sqrt(variance[0])
    return status
mean_accum_type = gsl_movstat_accum(mvacc_size, mvacc_init, mvacc_insert, mvacc_delete, mvacc_mean)
gsl_movstat_accum_mean = mean_accum_type
variance_accum_type = gsl_movstat_accum(mvacc_size, mvacc_init, mvacc_insert, mvacc_delete, mvacc_variance)
gsl_movstat_accum_variance = variance_accum_type
sd_accum_type = gsl_movstat_accum(mvacc_size, mvacc_init, mvacc_insert, mvacc_delete, mvacc_sd)
gsl_movstat_accum_sd = sd_accum_type
from .._err import gsl_error
