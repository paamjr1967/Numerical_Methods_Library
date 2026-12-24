"""Translated from randist/discrete.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _int
from .._types import gsl_ran_discrete_t

class gsl_stack_t(_Struct):
    __slots__ = ('N', 'v', 'i')

    def __init__(self, N=0, v=None, i=0):
        self.N = N
        self.v = v
        self.i = i

    def copy(self):
        return gsl_stack_t(self.N, self.v, self.i)

def new_stack(N):
    s = gsl_stack_t()
    s.N = N
    s.i = 0
    s.v = ([0] * N, 0)
    return s

def push_stack(s, v):
    if s.i >= s.N:
        return -1
    s.v[0][s.v[1] + s.i] = v
    s.i = s.i + 1
    return 0

def pop_stack(s):
    if s.i == 0:
        gsl_error('internal error - stack exhausted', 7)
        return 7
    s.i = s.i - 1 & 18446744073709551615
    return s.v[0][s.v[1] + s.i]

def size_stack(s):
    return s.i

def free_stack(s):
    pass

def gsl_ran_discrete_preproc(Kevents, ProbArray):
    ProbArray_b, ProbArray_o = ProbArray or _N
    pTotal = 0.0
    if Kevents < 1:
        gsl_error('number of events must be a positive integer', 4)
        return None
    for k in range(Kevents):
        if ProbArray_b[ProbArray_o + k] < 0.0:
            gsl_error('probabilities must be non-negative', 4)
            return None
        pTotal += ProbArray_b[ProbArray_o + k]
    g = gsl_ran_discrete_t()
    g.K = Kevents
    g.F = ([0.0] * Kevents, 0)
    g.A = ([0] * Kevents, 0)
    E = ([0.0] * Kevents, 0)
    if E is None:
        gsl_error('Cannot allocate memory for randevent', 8)
        return None
    for k in range(Kevents):
        E[0][E[1] + k] = ProbArray_b[ProbArray_o + k] / pTotal if pTotal else _fdiv(ProbArray_b[ProbArray_o + k], pTotal)
    mean = 1.0 / Kevents if Kevents else _fdiv(1.0, Kevents)
    nBigs = 0
    nSmalls = nBigs
    which = g.A
    which_b, which_o = which or _N
    for k in range(Kevents):
        if E[0][E[1] + k] < mean:
            nSmalls += 1
            which_b[which_o + k] = 0
        else:
            nBigs += 1
            which_b[which_o + k] = 1
    Bigs = new_stack(nBigs)
    Smalls = new_stack(nSmalls)
    for k in range(Kevents):
        Dest = Bigs if which_b[which_o + k] else Smalls
        status = push_stack(Dest, k)
        if status:
            gsl_error('failed to build stacks', 5)
            return None
    while size_stack(Smalls) > 0:
        s = pop_stack(Smalls)
        if size_stack(Bigs) == 0:
            g.A[0][g.A[1] + s] = s
            g.F[0][g.F[1] + s] = 1.0
            continue
        b = pop_stack(Bigs)
        g.A[0][g.A[1] + s] = b
        g.F[0][g.F[1] + s] = Kevents * E[0][E[1] + s]
        d = mean - E[0][E[1] + s]
        E[0][E[1] + s] += d
        E[0][E[1] + b] -= d
        if E[0][E[1] + b] < mean:
            push_stack(Smalls, b)
        elif E[0][E[1] + b] > mean:
            push_stack(Bigs, b)
        else:
            g.A[0][g.A[1] + b] = b
            g.F[0][g.F[1] + b] = 1.0
    while size_stack(Bigs) > 0:
        b = pop_stack(Bigs)
        g.A[0][g.A[1] + b] = b
        g.F[0][g.F[1] + b] = 1.0
    if size_stack(Smalls) != 0:
        gsl_error('Smalls stack has not been emptied', 7)
        return None
    for k in range(Kevents):
        g.F[0][g.F[1] + k] += k
        g.F[0][g.F[1] + k] = g.F[0][g.F[1] + k] / Kevents if Kevents else _fdiv(g.F[0][g.F[1] + k], Kevents)
    free_stack(Bigs)
    free_stack(Smalls)
    return g

def gsl_ran_discrete(r, g):
    c = 0
    u = gsl_rng_uniform(r)
    c = _int(u * g.K)
    f = g.F[0][g.F[1] + c]
    if f == 1.0:
        return c
    if u < f:
        return c
    else:
        return g.A[0][g.A[1] + c]

def gsl_ran_discrete_free(g):
    if not g is not None:
        return

def gsl_ran_discrete_pdf(k, g):
    p = 0.0
    K = g.K
    if k > K:
        return 0.0
    for i in range(K):
        f = g.F[0][g.F[1] + i]
        f = K * f - i
        if i == k:
            p += f
        elif k == g.A[0][g.A[1] + i]:
            p += 1.0 - f
    return p / K if K else _fdiv(p, K)
from .._err import gsl_error
from ..rng.inline import gsl_rng_uniform
