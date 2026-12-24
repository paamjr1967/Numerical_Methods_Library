"""Translated from qrng/qrng.c of the GNU Scientific Library 2.9.
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _vcpy
from .._types import gsl_qrng

def gsl_qrng_alloc(T, dimension):
    q = gsl_qrng()
    if q is None:
        gsl_error('allocation failed for qrng struct', 8)
        return None
    q.dimension = dimension
    q.state_size = T.state_size(dimension)
    q.state = _Mem(q.state_size)
    if q.state is None:
        gsl_error('allocation failed for qrng state', 8)
        return None
    q.type_ = T
    T.init_state(q.state, q.dimension)
    return q

def gsl_qrng_init(q):
    q.type_.init_state(q.state, q.dimension)

def gsl_qrng_memcpy(dest, src):
    if dest.type_ is not src.type_:
        gsl_error('generators must be of the same type', 4)
        return 4
    dest.dimension = src.dimension
    dest.state_size = src.state_size
    _vcpy(dest.state, src.state, src.state_size)
    return 0

def gsl_qrng_clone(q):
    r = gsl_qrng()
    if r is None:
        gsl_error('failed to allocate space for rng struct', 8)
        return None
    r.dimension = q.dimension
    r.state_size = q.state_size
    r.state = _Mem(r.state_size)
    if r.state is None:
        gsl_error('failed to allocate space for rng state', 8)
        return None
    r.type_ = q.type_
    _vcpy(r.state, q.state, q.state_size)
    return r

def gsl_qrng_name(q):
    return q.type_.name

def gsl_qrng_size(q):
    return q.state_size

def gsl_qrng_state(q):
    return q.state

def gsl_qrng_free(q):
    if not q is not None:
        return
from .._err import gsl_error
