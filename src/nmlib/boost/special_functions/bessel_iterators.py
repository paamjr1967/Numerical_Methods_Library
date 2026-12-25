"""bessel_iterators

Copyright 2018 John Maddock

Translated from boost/math/special_functions/bessel_iterators.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class bessel_jy_recurrence():
    def __init__(self):
        self.v = 0.0
        self.z = 0.0
    def init(self, v_, z_):
        self.v = v_
        self.z = z_
        return self
    def __call__(self, k):
        return [1.0, _div(-2.0 * (self.v + float(k)), self.z), 1.0]
class bessel_ik_recurrence():
    def __init__(self):
        self.v = 0.0
        self.z = 0.0
    def init(self, v_, z_):
        self.v = v_
        self.z = z_
        return self
    def __call__(self, k):
        return [1.0, _div(-2.0 * (self.v + float(k)), self.z), -1.0]
class bessel_j_backwards_iterator():
    def __init__(self):
        self.it = backward_recurrence_iterator_2()
    def init(self, v, x, J_v):
        self.it = backward_recurrence_iterator_2().init_2(bessel_jy_recurrence().init(v, x), J_v)
        if v < 0.0:
            _raise_domain_error('bessel_j_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v)
        return self
    def init_2(self, v, x, J_v_plus_1, J_v):
        self.it = backward_recurrence_iterator_2().init(bessel_jy_recurrence().init(v, x), J_v_plus_1, J_v)
        if v < -1.0:
            _raise_domain_error('bessel_j_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v)
        return self
    def op_inc(self):
        self.it.op_inc()
        return self
    def op_inc_2(self, _a):
        t = _cp(self)
        self.op_inc()
        return t
    def op_mul(self):
        return self.it.op_mul()
class bessel_i_backwards_iterator():
    def __init__(self):
        self.it = backward_recurrence_iterator()
    def init(self, v, x, I_v):
        self.it = backward_recurrence_iterator().init_2(bessel_ik_recurrence().init(v, x), I_v)
        if v < -1.0:
            _raise_domain_error('bessel_i_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v)
        return self
    def init_2(self, v, x, I_v_plus_1, I_v):
        self.it = backward_recurrence_iterator().init(bessel_ik_recurrence().init(v, x), I_v_plus_1, I_v)
        if v < -1.0:
            _raise_domain_error('bessel_i_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v)
        return self
    def init_3(self, v, x, I_v_plus_k, k):
        self.it = backward_recurrence_iterator().init_4(bessel_ik_recurrence().init(v, x), I_v_plus_k, _cp(k))
        if v + float(k.value) < -1.0:
            _raise_domain_error('bessel_i_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v + float(k.value))
        return self
    def init_4(self, v, x, I_v_plus_k_plus_1, I_v_plus_k, k):
        self.it = backward_recurrence_iterator().init_3(bessel_ik_recurrence().init(v, x), I_v_plus_k_plus_1, I_v_plus_k, _cp(k))
        if v + float(k.value) < -1.0:
            _raise_domain_error('bessel_i_backwards_iterator<%1%>', 'Order must be > 0 stable backwards recurrence but got %1%', v + float(k.value))
        return self
    def op_inc(self):
        self.it.op_inc()
        return self
    def op_inc_2(self, _a):
        t = _cp(self)
        self.op_inc()
        return t
    def op_mul(self):
        return self.it.op_mul()
class bessel_i_forwards_iterator():
    def __init__(self, v, x):
        self.it = forward_recurrence_iterator().init(bessel_ik_recurrence().init(v, x), cyl_bessel_i(v, x))
        if v > 1.0:
            _raise_domain_error('bessel_i_forwards_iterator<%1%>', 'Order must be < 0 stable forwards recurrence but got %1%', v)
    def op_inc(self):
        self.it.op_inc()
        return self
    def op_inc_2(self, _a):
        t = _cp(self)
        self.op_inc()
        return t
    def op_mul(self):
        return self.it.op_mul()

# names of other modules; imported last because the modules refer to each other
from ..special_functions.bessel import cyl_bessel_i
from ..tools.recurrence import backward_recurrence_iterator, backward_recurrence_iterator_2, forward_recurrence_iterator
