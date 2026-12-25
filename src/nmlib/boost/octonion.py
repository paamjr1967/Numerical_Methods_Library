"""octonion

(C) Copyright Hubert Holin 2001.

Translated from boost/math/octonion.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ._rt import *

class octonion():
    def __init__(self, requested_a, requested_b, requested_c, requested_d, requested_e, requested_f, requested_g, requested_h):
        self.a = requested_a
        self.b = requested_b
        self.c = requested_c
        self.d = requested_d
        self.e = requested_e
        self.f = requested_f
        self.g = requested_g
        self.h = requested_h
    def R_component_1(self):
        return self.a
    def R_component_2(self):
        return self.b
    def R_component_3(self):
        return self.c
    def R_component_4(self):
        return self.d
    def R_component_5(self):
        return self.e
    def R_component_6(self):
        return self.f
    def R_component_7(self):
        return self.g
    def R_component_8(self):
        return self.h
    def real(self):
        return self.a
    def unreal(self):
        return octonion(0.0, self.b, self.c, self.d, self.e, self.f, self.g, self.h)
    def op_iadd(self, rhs):
        self.a += rhs.R_component_1()
        self.b += rhs.R_component_2()
        self.c += rhs.R_component_3()
        self.d += rhs.R_component_4()
        self.e += rhs.R_component_5()
        self.f += rhs.R_component_6()
        self.g += rhs.R_component_7()
        self.h += rhs.R_component_8()
        return self
    def op_isub(self, rhs):
        self.a -= rhs.R_component_1()
        self.b -= rhs.R_component_2()
        self.c -= rhs.R_component_3()
        self.d -= rhs.R_component_4()
        self.e -= rhs.R_component_5()
        self.f -= rhs.R_component_6()
        self.g -= rhs.R_component_7()
        self.h -= rhs.R_component_8()
        return self
    def op_imul(self, rhs):
        ar = rhs.R_component_1()
        br = rhs.R_component_2()
        cr = rhs.R_component_3()
        dr = rhs.R_component_4()
        er = rhs.R_component_5()
        fr = rhs.R_component_6()
        gr = rhs.R_component_7()
        hr = rhs.R_component_8()
        at = self.a * ar - self.b * br - self.c * cr - self.d * dr - self.e * er - self.f * fr - self.g * gr - self.h * hr
        bt = self.a * br + self.b * ar + self.c * dr - self.d * cr + self.e * fr - self.f * er - self.g * hr + self.h * gr
        ct = self.a * cr - self.b * dr + self.c * ar + self.d * br + self.e * gr + self.f * hr - self.g * er - self.h * fr
        dt = self.a * dr + self.b * cr - self.c * br + self.d * ar + self.e * hr - self.f * gr + self.g * fr - self.h * er
        et = self.a * er - self.b * fr - self.c * gr - self.d * hr + self.e * ar + self.f * br + self.g * cr + self.h * dr
        ft = self.a * fr + self.b * er - self.c * hr + self.d * gr - self.e * br + self.f * ar - self.g * dr + self.h * cr
        gt = self.a * gr + self.b * hr + self.c * er - self.d * fr - self.e * cr + self.f * dr + self.g * ar - self.h * br
        ht = self.a * hr - self.b * gr + self.c * fr + self.d * er - self.e * dr - self.f * cr + self.g * br + self.h * ar
        self.a = at
        self.b = bt
        self.c = ct
        self.d = dt
        self.e = et
        self.f = ft
        self.g = gt
        self.h = ht
        return self
    def op_idiv(self, rhs):
        tr = _valarray(8)
        tr[0] = rhs.R_component_1()
        tr[1] = rhs.R_component_2()
        tr[2] = rhs.R_component_3()
        tr[3] = rhs.R_component_4()
        tr[4] = rhs.R_component_5()
        tr[5] = rhs.R_component_6()
        tr[6] = rhs.R_component_7()
        tr[7] = rhs.R_component_8()
        mixam = _div(1.0, abs(tr).max_())
        tr = tr * mixam
        tt = _valarray(8)
        tt[0] = self.a * tr[0] + self.b * tr[1] + self.c * tr[2] + self.d * tr[3] + self.e * tr[4] + self.f * tr[5] + self.g * tr[6] + self.h * tr[7]
        tt[1] = -self.a * tr[1] + self.b * tr[0] - self.c * tr[3] + self.d * tr[2] - self.e * tr[5] + self.f * tr[4] + self.g * tr[7] - self.h * tr[6]
        tt[2] = -self.a * tr[2] + self.b * tr[3] + self.c * tr[0] - self.d * tr[1] - self.e * tr[6] - self.f * tr[7] + self.g * tr[4] + self.h * tr[5]
        tt[3] = -self.a * tr[3] - self.b * tr[2] + self.c * tr[1] + self.d * tr[0] - self.e * tr[7] + self.f * tr[6] - self.g * tr[5] + self.h * tr[4]
        tt[4] = -self.a * tr[4] + self.b * tr[5] + self.c * tr[6] + self.d * tr[7] + self.e * tr[0] - self.f * tr[1] - self.g * tr[2] - self.h * tr[3]
        tt[5] = -self.a * tr[5] - self.b * tr[4] + self.c * tr[7] - self.d * tr[6] + self.e * tr[1] + self.f * tr[0] + self.g * tr[3] - self.h * tr[2]
        tt[6] = -self.a * tr[6] - self.b * tr[7] - self.c * tr[4] + self.d * tr[5] + self.e * tr[2] - self.f * tr[3] + self.g * tr[0] + self.h * tr[1]
        tt[7] = -self.a * tr[7] + self.b * tr[6] - self.c * tr[5] - self.d * tr[4] + self.e * tr[3] + self.f * tr[2] - self.g * tr[1] + self.h * tr[0]
        tr = tr * tr
        tt = tt * _div(mixam, tr.sum_())
        self.a = tt[0]
        self.b = tt[1]
        self.c = tt[2]
        self.d = tt[3]
        self.e = tt[4]
        self.f = tt[5]
        self.g = tt[6]
        self.h = tt[7]
        return self
    def op_idiv_2(self, rhs):
        self.a = _div(self.a, rhs)
        self.b = _div(self.b, rhs)
        self.c = _div(self.c, rhs)
        self.d = _div(self.d, rhs)
        self.e = _div(self.e, rhs)
        self.f = _div(self.f, rhs)
        self.g = _div(self.g, rhs)
        self.h = _div(self.h, rhs)
        return self
def op_add_3(lhs, rhs):
    res = _cp(lhs)
    res.op_iadd(rhs)
    return res
def op_sub(lhs, rhs):
    res = _cp(lhs)
    res.op_isub(rhs)
    return res
def op_mul_5(lhs, rhs):
    res = _cp(lhs)
    res.op_imul(rhs)
    return res
def op_mul_6(lhs, rhs):
    res = octonion(lhs, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    res.op_imul(rhs)
    return res
def op_div(lhs, rhs):
    res = _cp(lhs)
    res.op_idiv(rhs)
    return res
def op_div_2(lhs, rhs):
    res = _cp(lhs)
    res.op_idiv_2(rhs)
    return res
def op_add_4(o):
    return _cp(o)
def op_sub_2(o):
    return octonion(-o.R_component_1(), -o.R_component_2(), -o.R_component_3(), -o.R_component_4(), -o.R_component_5(), -o.R_component_6(), -o.R_component_7(), -o.R_component_8())
def real(o):
    return o.real()
def unreal(o):
    return o.unreal()
def abs_(o):
    temp = _valarray(8)
    temp[0] = o.R_component_1()
    temp[1] = o.R_component_2()
    temp[2] = o.R_component_3()
    temp[3] = o.R_component_4()
    temp[4] = o.R_component_5()
    temp[5] = o.R_component_6()
    temp[6] = o.R_component_7()
    temp[7] = o.R_component_8()
    maxim = abs(temp).max_()
    if maxim == 0.0:
        return maxim
    mixam = _div(1.0, maxim)
    temp = temp * mixam
    temp = temp * temp
    return maxim * _sqrt(temp.sum_())
def conj(o):
    return octonion(o.R_component_1(), -o.R_component_2(), -o.R_component_3(), -o.R_component_4(), -o.R_component_5(), -o.R_component_6(), -o.R_component_7(), -o.R_component_8())
def exp(o):
    u = _exp(real(o))
    z = abs_(unreal(o))
    w = sinc_pi(z)
    return op_mul_6(u, octonion(_cos(z), w * o.R_component_2(), w * o.R_component_3(), w * o.R_component_4(), w * o.R_component_5(), w * o.R_component_6(), w * o.R_component_7(), w * o.R_component_8()))
def cos(o):
    z = abs_(unreal(o))
    w = -_sin(o.real()) * sinhc_pi_2(z)
    return octonion(_cos(o.real()) * _cosh(z), w * o.R_component_2(), w * o.R_component_3(), w * o.R_component_4(), w * o.R_component_5(), w * o.R_component_6(), w * o.R_component_7(), w * o.R_component_8())
def sin(o):
    z = abs_(unreal(o))
    w = _cos(o.real()) * sinhc_pi_2(z)
    return octonion(_sin(o.real()) * _cosh(z), w * o.R_component_2(), w * o.R_component_3(), w * o.R_component_4(), w * o.R_component_5(), w * o.R_component_6(), w * o.R_component_7(), w * o.R_component_8())
def tan(o):
    return op_div(sin(o), cos(o))
def cosh(o):
    return op_div_2(op_add_3(exp(op_add_4(o)), exp(op_sub_2(o))), 2.0)
def sinh(o):
    return op_div_2(op_sub(exp(op_add_4(o)), exp(op_sub_2(o))), 2.0)
def tanh(o):
    return op_div(sinh(o), cosh(o))
def pow_(o, n):
    if n > 1:
        m = n >> 1
        result = pow_(o, m)
        result.op_imul(result)
        if n != m << 1:
            result.op_imul(o)
        return result
    if n == 1:
        return _cp(o)
    if n == 0:
        return octonion(1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    return pow_(op_div(octonion(1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0), o), -n)

# names of other modules; imported last because the modules refer to each other
from .special_functions.sinc import sinc_pi
from .special_functions.sinhc import sinhc_pi_2
