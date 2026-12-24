"""Translated from sum/work_u.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._types import gsl_sum_levin_u_workspace

def gsl_sum_levin_u_alloc(n):
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    w = gsl_sum_levin_u_workspace()
    if w is None:
        gsl_error('failed to allocate struct', 8)
        return None
    w.q_num = ([0.0] * n, 0)
    if w.q_num is None:
        gsl_error('failed to allocate space for q_num', 8)
        return None
    w.q_den = ([0.0] * n, 0)
    if w.q_den is None:
        gsl_error('failed to allocate space for q_den', 8)
        return None
    w.dq_num = ([0.0] * (n * n), 0)
    if w.dq_num is None:
        gsl_error('failed to allocate space for dq_num', 8)
        return None
    w.dq_den = ([0.0] * (n * n), 0)
    if w.dq_den is None:
        gsl_error('failed to allocate space for dq_den', 8)
        return None
    w.dsum = ([0.0] * n, 0)
    if w.dsum is None:
        gsl_error('failed to allocate space for dsum', 8)
        return None
    w.size = n
    w.terms_used = 0
    w.sum_plain = 0.0
    return w

def gsl_sum_levin_u_free(w):
    if not w is not None:
        return
from .._err import gsl_error
