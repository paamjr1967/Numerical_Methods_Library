"""Translated from filter/gaussian.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cptr, _exp, _fdiv, _imod, _pn, _ps
from .._types import gsl_filter_gaussian_workspace, gsl_movstat_accum

class ringbuf(_Struct):
    __slots__ = ('array', 'head', 'tail', 'size')

    def __init__(self, array=None, head=0, tail=0, size=0):
        self.array = array
        self.head = head
        self.tail = tail
        self.size = size

    def copy(self):
        return ringbuf(self.array, self.head, self.tail, self.size)

class gaussian_state_t(_Struct):
    __slots__ = ('n', 'window', 'rbuf')

    def __init__(self, n=0, window=None, rbuf=None):
        self.n = n
        self.window = window
        self.rbuf = rbuf

    def copy(self):
        return gaussian_state_t(self.n, self.window, self.rbuf)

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
        n = b.size - b.head + b.tail + 1 if b.head > b.tail else b.tail - b.head + 1
        for i in range(n):
            dest_b[dest_o + (n - i - 1)] = b.array[0][b.array[1] + _imod(b.head + i, b.size)]
        return n & 18446744073709551615

def gsl_filter_gaussian_alloc(K):
    H = K // 2
    w = gsl_filter_gaussian_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.K = 2 * H + 1
    w.kernel = ([0.0] * w.K, 0)
    if w.kernel is None:
        gsl_filter_gaussian_free(w)
        gsl_error('failed to allocate space for kernel', 8)
        return None
        return None
    state_size = gaussian_size(w.K)
    w.movstat_workspace_p = gsl_movstat_alloc_with_size(state_size, H, H)
    if not w.movstat_workspace_p is not None:
        gsl_filter_gaussian_free(w)
        gsl_error('failed to allocate space for movstat workspace', 8)
        return None
    return w

def gsl_filter_gaussian_free(w):
    if w.movstat_workspace_p is not None:
        gsl_movstat_free(w.movstat_workspace_p)

def gsl_filter_gaussian(endtype, alpha, order, x, y, w):
    if x.size != y.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    elif alpha <= 0.0:
        gsl_error('alpha must be positive', 1)
        return 1
    else:
        kernel = gsl_vector_view_array(w.kernel, w.K)
        gsl_filter_gaussian_kernel(alpha, order, 1, kernel.vector)
        status = gsl_movstat_apply_accum(endtype, x, gaussian_accum_type, w.kernel, y, None, w.movstat_workspace_p)
        return status

def gsl_filter_gaussian_kernel(alpha, order, normalize, kernel):
    N = kernel.size
    if alpha <= 0.0:
        gsl_error('alpha must be positive', 1)
        return 1
    elif order > 10:
        gsl_error('derivative order is too large', 1)
        return 1
    else:
        half = 0.5 * (N - 1.0)
        sum = 0.0
        if N == 1:
            if order == 0:
                gsl_vector_set(kernel, 0, 1.0)
            else:
                gsl_vector_set(kernel, 0, 0.0)
            return 0
        for i in range(N):
            xi = (float(i) - half) / half if half else _fdiv(float(i) - half, half)
            yi = alpha * xi
            gi = _exp(-0.5 * yi * yi)
            gsl_vector_set(kernel, i, gi)
            sum += gi
        if normalize:
            gsl_vector_scale(kernel, 1.0 / sum if sum else _fdiv(1.0, sum))
        if order > 0:
            beta = -0.5 * alpha * alpha
            q = [0.0] * 11
            q[0] = _fdiv(1.0, gsl_pow_uint(half, order))
            for i in range(1, 10 + 1):
                q[i] = 0.0
            for k in range(1, order + 1):
                qm1 = q[0]
                q[0] = q[1]
                for i in range(1, k + 1):
                    tmp = q[i]
                    q[i] = (i + 1.0) * q[i + 1] + 2.0 * beta * qm1
                    qm1 = tmp
            for i in range(N):
                xi = (float(i) - half) / half if half else _fdiv(float(i) - half, half)
                qn = gsl_poly_eval((q, 0), order + 1, xi)
                wn = gsl_vector_ptr(kernel, i)
                wn[0][wn[1]] *= qn
        return 0

def gaussian_size(n):
    size = 0
    size += 24
    size += n * 8
    size += ringbuf_size(n)
    return size

def gaussian_init(n, vstate):
    state = _ps(vstate, gaussian_state_t)
    state.n = n
    state.window = _pn(_cptr(vstate, 24), 8, 0.0)
    state.rbuf = _ps(_cptr(state.window, n * 8), ringbuf)
    ringbuf_init(n, state.rbuf)
    return 0

def gaussian_insert(x, vstate):
    state = _ps(vstate, gaussian_state_t)
    ringbuf_insert(x, state.rbuf)
    return 0

def gaussian_delete(vstate):
    state = _ps(vstate, gaussian_state_t)
    if not ringbuf_is_empty(state.rbuf):
        ringbuf_pop_back(state.rbuf)
    return 0

def gaussian_get(params, result, vstate):
    state = _ps(vstate, gaussian_state_t)
    kernel = _pn(params, 8, 0.0)
    kernel_b, kernel_o = kernel or _N
    n = ringbuf_copy(state.window, state.rbuf)
    sum = 0.0
    for i in range(n):
        sum += state.window[0][state.window[1] + i] * kernel_b[kernel_o + (n - i - 1)]
    result[0][result[1]] = sum
    return 0
gaussian_accum_type = gsl_movstat_accum(gaussian_size, gaussian_init, gaussian_insert, gaussian_delete, gaussian_get)
from .._err import gsl_error
from ..movstat.alloc import gsl_movstat_alloc_with_size, gsl_movstat_free
from ..movstat.apply import gsl_movstat_apply_accum
from ..poly.eval import gsl_poly_eval
from ..sys.pow_int import gsl_pow_uint
from ..vector.vector import gsl_vector_ptr, gsl_vector_set
from ..vector.oper import gsl_vector_scale
from ..vector.view import gsl_vector_view_array
