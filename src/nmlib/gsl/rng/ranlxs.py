"""Translated from rng/ranlxs.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _i32, _i64, _idiv, _imod, _int, _ps
from .._types import gsl_rng_type

class ranlxs_state_t(_Struct):
    __slots__ = ('xdbl', 'ydbl', 'carry', 'xflt', 'ir', 'jr', 'is_', 'is_old', 'pr')

    def __init__(self, xdbl=None, ydbl=None, carry=0.0, xflt=None, ir=0, jr=0, is_=0, is_old=0, pr=0):
        self.xdbl = [0.0] * 12 if xdbl is None else xdbl
        self.ydbl = [0.0] * 12 if ydbl is None else ydbl
        self.carry = carry
        self.xflt = [0.0] * 24 if xflt is None else xflt
        self.ir = ir
        self.jr = jr
        self.is_ = is_
        self.is_old = is_old
        self.pr = pr

    def copy(self):
        return ranlxs_state_t(list(self.xdbl), list(self.ydbl), self.carry, list(self.xflt), self.ir, self.jr, self.is_, self.is_old, self.pr)
next = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 0]
snext = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 0]
sbase = 16777216.0
sone_bit = 5.960464477539063e-08
one_bit = 3.552713678800501e-15
shift = 268435456.0

def increment_state(state):
    xflt = (state.xflt, 0)
    xflt_b, xflt_o = xflt or _N
    xdbl = (state.xdbl, 0)
    xdbl_b, xdbl_o = xdbl or _N
    ydbl = (state.ydbl, 0)
    ydbl_b, ydbl_o = ydbl or _N
    carry = state.carry
    ir = state.ir
    jr = state.jr
    k = 0
    while ir > 0:
        y1 = xdbl_b[xdbl_o + jr] - xdbl_b[xdbl_o + ir]
        y2 = y1 - carry
        if y2 < 0.0:
            carry = one_bit
            y2 += 1.0
        else:
            carry = 0.0
        xdbl_b[xdbl_o + ir] = y2
        ir = next[ir] & 4294967295
        jr = next[jr] & 4294967295
        k += 1
    kmax = _i32(state.pr - 12)
    while k <= kmax:
        y1 = xdbl_b[xdbl_o + 7] - xdbl_b[xdbl_o]
        y1 -= carry
        y2 = xdbl_b[xdbl_o + 8] - xdbl_b[xdbl_o + 1]
        if y1 < 0.0:
            y2 -= one_bit
            y1 += 1.0
        xdbl_b[xdbl_o] = y1
        y3 = xdbl_b[xdbl_o + 9] - xdbl_b[xdbl_o + 2]
        if y2 < 0.0:
            y3 -= one_bit
            y2 += 1.0
        xdbl_b[xdbl_o + 1] = y2
        y1 = xdbl_b[xdbl_o + 10] - xdbl_b[xdbl_o + 3]
        if y3 < 0.0:
            y1 -= one_bit
            y3 += 1.0
        xdbl_b[xdbl_o + 2] = y3
        y2 = xdbl_b[xdbl_o + 11] - xdbl_b[xdbl_o + 4]
        if y1 < 0.0:
            y2 -= one_bit
            y1 += 1.0
        xdbl_b[xdbl_o + 3] = y1
        y3 = xdbl_b[xdbl_o] - xdbl_b[xdbl_o + 5]
        if y2 < 0.0:
            y3 -= one_bit
            y2 += 1.0
        xdbl_b[xdbl_o + 4] = y2
        y1 = xdbl_b[xdbl_o + 1] - xdbl_b[xdbl_o + 6]
        if y3 < 0.0:
            y1 -= one_bit
            y3 += 1.0
        xdbl_b[xdbl_o + 5] = y3
        y2 = xdbl_b[xdbl_o + 2] - xdbl_b[xdbl_o + 7]
        if y1 < 0.0:
            y2 -= one_bit
            y1 += 1.0
        xdbl_b[xdbl_o + 6] = y1
        y3 = xdbl_b[xdbl_o + 3] - xdbl_b[xdbl_o + 8]
        if y2 < 0.0:
            y3 -= one_bit
            y2 += 1.0
        xdbl_b[xdbl_o + 7] = y2
        y1 = xdbl_b[xdbl_o + 4] - xdbl_b[xdbl_o + 9]
        if y3 < 0.0:
            y1 -= one_bit
            y3 += 1.0
        xdbl_b[xdbl_o + 8] = y3
        y2 = xdbl_b[xdbl_o + 5] - xdbl_b[xdbl_o + 10]
        if y1 < 0.0:
            y2 -= one_bit
            y1 += 1.0
        xdbl_b[xdbl_o + 9] = y1
        y3 = xdbl_b[xdbl_o + 6] - xdbl_b[xdbl_o + 11]
        if y2 < 0.0:
            y3 -= one_bit
            y2 += 1.0
        xdbl_b[xdbl_o + 10] = y2
        if y3 < 0.0:
            carry = one_bit
            y3 += 1.0
        else:
            carry = 0.0
        xdbl_b[xdbl_o + 11] = y3
        k += 12
    kmax = _i32(state.pr)
    while k < kmax:
        y1 = xdbl_b[xdbl_o + jr] - xdbl_b[xdbl_o + ir]
        y2 = y1 - carry
        if y2 < 0.0:
            carry = one_bit
            y2 += 1.0
        else:
            carry = 0.0
        xdbl_b[xdbl_o + ir] = y2
        ydbl_b[ydbl_o + ir] = y2 + shift
        ir = next[ir] & 4294967295
        jr = next[jr] & 4294967295
        k += 1
    ydbl_b[ydbl_o + ir] = xdbl_b[xdbl_o + ir] + shift
    k = next[ir]
    while k > 0:
        ydbl_b[ydbl_o + k] = xdbl_b[xdbl_o + k] + shift
        k = next[k]
    k = 0
    m = 0
    while k < 12:
        x = xdbl_b[xdbl_o + k]
        y2 = ydbl_b[ydbl_o + k] - shift
        if y2 > x:
            y2 -= sone_bit
        y1 = (x - y2) * sbase
        xflt_b[xflt_o + ((m := (m + 1)) - 1)] = y1
        xflt_b[xflt_o + ((m := (m + 1)) - 1)] = y2
        k += 1
    state.ir = ir
    state.is_ = 2 * ir & 4294967295
    state.is_old = 2 * ir & 4294967295
    state.jr = jr
    state.carry = carry

def ranlxs_get_double(vstate):
    state = _ps(vstate, ranlxs_state_t)
    is_ = snext[state.is_] & 4294967295
    state.is_ = is_
    if is_ == state.is_old:
        increment_state(state)
    return state.xflt[state.is_]

def ranlxs_get(vstate):
    return _int(ranlxs_get_double(vstate) * 16777216.0) & 18446744073709551615

def ranlxs_set_lux(vstate, s, luxury):
    state = _ps(vstate, ranlxs_state_t)
    xbit = [0] * 31
    if s == 0:
        s = 1
    seed = _i64(s)
    i = _i32(seed & 18446744073709551615 & 2147483647)
    for k in range(31):
        xbit[k] = _imod(i, 2)
        i = _idiv(i, 2)
    ibit = 0
    jbit = 18
    for k in range(12):
        x = 0.0
        for m in range(1, 48 + 1):
            y = float(xbit[ibit])
            x += x + y
            xbit[ibit] = _imod(xbit[ibit] + xbit[jbit], 2)
            ibit = _imod(ibit + 1, 31)
            jbit = _imod(jbit + 1, 31)
        state.xdbl[k] = one_bit * x
    state.carry = 0.0
    state.ir = 0
    state.jr = 7
    state.is_ = 23
    state.is_old = 0
    state.pr = luxury

def ranlxs0_set(vstate, s):
    ranlxs_set_lux(vstate, s, 109)

def ranlxs1_set(vstate, s):
    ranlxs_set_lux(vstate, s, 202)

def ranlxs2_set(vstate, s):
    ranlxs_set_lux(vstate, s, 397)
ranlxs0_type = gsl_rng_type('ranlxs0', 16777215, 0, 416, ranlxs0_set, ranlxs_get, ranlxs_get_double)
ranlxs1_type = gsl_rng_type('ranlxs1', 16777215, 0, 416, ranlxs1_set, ranlxs_get, ranlxs_get_double)
ranlxs2_type = gsl_rng_type('ranlxs2', 16777215, 0, 416, ranlxs2_set, ranlxs_get, ranlxs_get_double)
gsl_rng_ranlxs0 = ranlxs0_type
gsl_rng_ranlxs1 = ranlxs1_type
gsl_rng_ranlxs2 = ranlxs2_type
