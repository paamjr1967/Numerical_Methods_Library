"""Translated from rng/ranlxd.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _i32, _i64, _idiv, _imod, _int, _ps
from .._types import gsl_rng_type

class ranlxd_state_t(_Struct):
    __slots__ = ('xdbl', 'carry', 'ir', 'jr', 'ir_old', 'pr')

    def __init__(self, xdbl=None, carry=0.0, ir=0, jr=0, ir_old=0, pr=0):
        self.xdbl = [0.0] * 12 if xdbl is None else xdbl
        self.carry = carry
        self.ir = ir
        self.jr = jr
        self.ir_old = ir_old
        self.pr = pr

    def copy(self):
        return ranlxd_state_t(list(self.xdbl), self.carry, self.ir, self.jr, self.ir_old, self.pr)
next = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 0]
one_bit = 3.552713678800501e-15

def increment_state(state):
    xdbl = (state.xdbl, 0)
    xdbl_b, xdbl_o = xdbl or _N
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
        ir = next[ir] & 4294967295
        jr = next[jr] & 4294967295
        k += 1
    state.ir = ir
    state.ir_old = ir
    state.jr = jr
    state.carry = carry

def ranlxd_get(vstate):
    return _int(ranlxd_get_double(vstate) * 4294967296.0) & 18446744073709551615

def ranlxd_get_double(vstate):
    state = _ps(vstate, ranlxd_state_t)
    ir = _i32(state.ir)
    state.ir = next[ir] & 4294967295
    if state.ir == state.ir_old:
        increment_state(state)
    return state.xdbl[state.ir]

def ranlxd_set_lux(vstate, s, luxury):
    state = _ps(vstate, ranlxd_state_t)
    xbit = [0] * 31
    if s == 0:
        s = 1
    seed = _i64(s)
    i = _i32(seed & 18446744073709551615 & 4294967295)
    for k in range(31):
        xbit[k] = _imod(i, 2)
        i = _idiv(i, 2)
    ibit = 0
    jbit = 18
    for k in range(12):
        x = 0.0
        for l in range(1, 48 + 1):
            y = float(_imod(xbit[ibit] + 1, 2))
            x += x + y
            xbit[ibit] = _imod(xbit[ibit] + xbit[jbit], 2)
            ibit = _imod(ibit + 1, 31)
            jbit = _imod(jbit + 1, 31)
        state.xdbl[k] = one_bit * x
    state.carry = 0.0
    state.ir = 11
    state.jr = 7
    state.ir_old = 0
    state.pr = luxury

def ranlxd1_set(vstate, s):
    ranlxd_set_lux(vstate, s, 202)

def ranlxd2_set(vstate, s):
    ranlxd_set_lux(vstate, s, 397)
ranlxd1_type = gsl_rng_type('ranlxd1', 4294967295, 0, 120, ranlxd1_set, ranlxd_get, ranlxd_get_double)
ranlxd2_type = gsl_rng_type('ranlxd2', 4294967295, 0, 120, ranlxd2_set, ranlxd_get, ranlxd_get_double)
gsl_rng_ranlxd1 = ranlxd1_type
gsl_rng_ranlxd2 = ranlxd2_type
