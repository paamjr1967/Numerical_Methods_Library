"""quaternion

(C) Copyright Hubert Holin 2001.

Translated from boost/math/quaternion.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ._rt import *

def swap(a, b):
    t = a[0][a[1]]
    a[0][a[1]] = b[0][b[1]]
    b[0][b[1]] = t
class quaternion():
    def __init__(self):
        self.a = 0.0
        self.b = 0.0
        self.c = 0.0
        self.d = 0.0
    def init(self, requested_a, requested_b, requested_c, requested_d):
        self.a = requested_a
        self.b = requested_b
        self.c = requested_c
        self.d = requested_d
        return self
    def init_2(self, a_recopier):
        self.a = a_recopier.R_component_1()
        self.b = a_recopier.R_component_2()
        self.c = a_recopier.R_component_3()
        self.d = a_recopier.R_component_4()
        return self
    def init_3(self, a_recopier):
        self.a = a_recopier.R_component_1()
        self.b = a_recopier.R_component_2()
        self.c = a_recopier.R_component_3()
        self.d = a_recopier.R_component_4()
        return self
    def real(self):
        return self.a
    def unreal(self):
        return quaternion().init(0.0, self.b, self.c, self.d)
    def R_component_1(self):
        return self.a
    def R_component_2(self):
        return self.b
    def R_component_3(self):
        return self.c
    def R_component_4(self):
        return self.d
    def swap(self, o):
        swap((self.__dict__, 'a'), (o.__dict__, 'a'))
        swap((self.__dict__, 'b'), (o.__dict__, 'b'))
        swap((self.__dict__, 'c'), (o.__dict__, 'c'))
        swap((self.__dict__, 'd'), (o.__dict__, 'd'))
    def op_imul(self, rhs):
        ar = rhs.R_component_1()
        br = rhs.R_component_2()
        cr = rhs.R_component_3()
        dr = rhs.R_component_4()
        result = quaternion().init(self.a * ar - self.b * br - self.c * cr - self.d * dr, self.a * br + self.b * ar + self.c * dr - self.d * cr, self.a * cr - self.b * dr + self.c * ar + self.d * br, self.a * dr + self.b * cr - self.c * br + self.d * ar)
        self.swap(result)
        return self
    def op_idiv(self, rhs):
        ar = rhs.R_component_1()
        br = rhs.R_component_2()
        cr = rhs.R_component_3()
        dr = rhs.R_component_4()
        denominator = ar * ar + br * br + cr * cr + dr * dr
        result = quaternion().init(_div(self.a * ar + self.b * br + self.c * cr + self.d * dr, denominator), _div(-self.a * br + self.b * ar - self.c * dr + self.d * cr, denominator), _div(-self.a * cr + self.b * dr + self.c * ar - self.d * br, denominator), _div(-self.a * dr - self.b * cr + self.c * br + self.d * ar, denominator))
        self.swap(result)
        return self
def op_add_5(a, b):
    return quaternion().init(a.R_component_1() + b.R_component_1(), a.R_component_2() + b.R_component_2(), a.R_component_3() + b.R_component_3(), a.R_component_4() + b.R_component_4())
def op_sub_3(a, b):
    return quaternion().init(a.R_component_1() - b.R_component_1(), a.R_component_2() - b.R_component_2(), a.R_component_3() - b.R_component_3(), a.R_component_4() - b.R_component_4())
def op_mul_7(a, b):
    return quaternion().init(a * b.R_component_1(), a * b.R_component_2(), a * b.R_component_3(), a * b.R_component_4())
def op_mul_8(a, b):
    result = quaternion().init_2(a)
    result.op_imul(b)
    return quaternion().init_3(result)
def op_div_3(a, b):
    return quaternion().init(_div(a.R_component_1(), b), _div(a.R_component_2(), b), _div(a.R_component_3(), b), _div(a.R_component_4(), b))
def op_div_4(a, b):
    result = quaternion().init_2(a)
    result.op_idiv(b)
    return quaternion().init_3(result)
def op_add_6(q):
    return q
def op_sub_4(q):
    return quaternion().init(-q.R_component_1(), -q.R_component_2(), -q.R_component_3(), -q.R_component_4())
def real_2(q):
    return q.real()
def unreal_2(q):
    return q.unreal()
def sup(q):
    return max(max(abs(q.R_component_1()), abs(q.R_component_2())), max(abs(q.R_component_3()), abs(q.R_component_4())))
def abs__2(q):
    maxim = sup(q)
    if maxim == 0.0:
        return maxim
    mixam = _div(1.0, maxim)
    a = q.R_component_1() * mixam
    b = q.R_component_2() * mixam
    c = q.R_component_3() * mixam
    d = q.R_component_4() * mixam
    a *= a
    b *= b
    c *= c
    d *= d
    return maxim * _sqrt(a + b + c + d)
def conj_2(q):
    return quaternion().init(q.R_component_1(), -q.R_component_2(), -q.R_component_3(), -q.R_component_4())
def exp_2(q):
    u = _exp(real_2(q))
    z = abs__2(unreal_2(q))
    w = sinc_pi(z)
    return op_mul_7(u, quaternion().init(_cos(z), w * q.R_component_2(), w * q.R_component_3(), w * q.R_component_4()))
def cos_2(q):
    z = abs__2(unreal_2(q))
    w = -_sin(q.real()) * sinhc_pi_2(z)
    return quaternion().init(_cos(q.real()) * _cosh(z), w * q.R_component_2(), w * q.R_component_3(), w * q.R_component_4())
def sin_2(q):
    z = abs__2(unreal_2(q))
    w = _cos(q.real()) * sinhc_pi_2(z)
    return quaternion().init(_sin(q.real()) * _cosh(z), w * q.R_component_2(), w * q.R_component_3(), w * q.R_component_4())
def tan_2(q):
    return op_div_4(sin_2(q), cos_2(q))
def cosh_2(q):
    return op_div_3(op_add_5(exp_2(op_add_6(q)), exp_2(op_sub_4(q))), 2.0)
def sinh_2(q):
    return op_div_3(op_sub_3(exp_2(op_add_6(q)), exp_2(op_sub_4(q))), 2.0)
def tanh_2(q):
    return op_div_4(sinh_2(q), cosh_2(q))
def pow__2(q, n):
    if n > 1:
        m = n >> 1
        result = pow__2(q, m)
        result.op_imul(result)
        if n != m << 1:
            result.op_imul(q)
        return quaternion().init_3(result)
    if n == 1:
        return quaternion().init_2(q)
    if n == 0:
        return quaternion().init(1.0, 0.0, 0.0, 0.0)
    return pow__2(op_div_4(quaternion().init(1.0, 0.0, 0.0, 0.0), q), -n)

# names of other modules; imported last because the modules refer to each other
from .special_functions.sinc import sinc_pi
from .special_functions.sinhc import sinhc_pi_2
