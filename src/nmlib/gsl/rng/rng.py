"""Translated from rng/rng.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _cptr, _printf, _vcpy
from .._types import gsl_rng

def gsl_rng_alloc(T):
    r = gsl_rng()
    if r is None:
        gsl_error('failed to allocate space for rng struct', 8)
        return None
    r.state = _Mem(T.size)
    if r.state is None:
        gsl_error('failed to allocate space for rng state', 8)
        return None
    r.type_ = T
    gsl_rng_set(r, _mt.gsl_rng_default_seed)
    return r

def gsl_rng_memcpy(dest, src):
    if dest.type_ is not src.type_:
        gsl_error('generators must be of the same type', 4)
        return 4
    _vcpy(dest.state, src.state, src.type_.size)
    return 0

def gsl_rng_clone(q):
    r = gsl_rng()
    if r is None:
        gsl_error('failed to allocate space for rng struct', 8)
        return None
    r.state = _Mem(q.type_.size)
    if r.state is None:
        gsl_error('failed to allocate space for rng state', 8)
        return None
    r.type_ = q.type_
    _vcpy(r.state, q.state, q.type_.size)
    return r

def gsl_rng_set(r, seed):
    r.type_.set_(r.state, seed)

def gsl_rng_max(r):
    return r.type_.max_

def gsl_rng_min(r):
    return r.type_.min_

def gsl_rng_name(r):
    return r.type_.name

def gsl_rng_size(r):
    return r.type_.size

def gsl_rng_state(r):
    return r.state

def gsl_rng_print_state(r):
    p = r.state
    n = r.type_.size
    for i in range(n):
        _printf('%.2x', (_t1 := _cptr(p, i))[0][_t1[1]])

def gsl_rng_free(r):
    if not r is not None:
        return
from .._err import gsl_error
from ..rng import mt as _mt
