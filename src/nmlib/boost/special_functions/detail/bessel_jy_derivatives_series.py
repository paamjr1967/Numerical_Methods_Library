"""bessel_jy_derivatives_series

Copyright (c) 2013 Anton Bikineev

Translated from boost/math/special_functions/detail/bessel_jy_derivatives_series.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

_function_52 = None
def function_52():
    global _function_52
    if _function_52 is None:
        _function_52 = 'bessel_y_derivative_small_z_series<%1%>(%1%,%1%)'
    return _function_52
class bessel_j_derivative_small_z_series_term():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.term = 1.0
        self.mult = x/2.0
        self.mult *= -self.mult
        if self.v == 0.0:
            self.iterate()
    def __call__(self):
        r = self.term * (self.v + float(2 * self.N))
        self.iterate()
        return r
    def iterate(self):
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) + self.v))
def bessel_j_derivative_small_z_series(v, x):
    prefix = 0.0
    if v < 170.0:
        prefix = _div(_pow(x/2.0, v - 1.0)/2.0, tgamma_5(v + 1.0))
    else:
        prefix = (v - 1.0) * _log(x/2.0) - 0.6931471805599453 - lgamma_4(v + 1.0)
        prefix = _exp(prefix)
    if 0.0 == prefix:
        return prefix
    s = bessel_j_derivative_small_z_series_term(v, x)
    max_iter = [1000000]
    result = sum_series_27(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::bessel_j_derivative_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    return prefix * result
class bessel_y_derivative_small_z_series_term_a():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        self.mult *= -self.mult
        self.term = 1.0
    def __call__(self):
        r = self.term * (-self.v + float(2 * self.N))
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) - self.v))
        return r
class bessel_y_derivative_small_z_series_term_b():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        self.mult *= -self.mult
        self.term = 1.0
    def __call__(self):
        r = self.term * (self.v + float(2 * self.N))
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) + self.v))
        return r
def bessel_y_derivative_small_z_series(v, x):
    prefix = 0.0
    gam = 0.0
    p = _log(x/2.0)
    scale = 1.0
    need_logs = v >= 170.0 or _div(log_max_value(), v) < abs(p)
    if not need_logs:
        gam = tgamma_5(v)
        p = _pow(x/2.0, v + 1.0) * 2.0
        if 1.7976931348623157e+308 * p < gam:
            scale = _div(scale, gam)
            gam = 1.0
            if 1.7976931348623157e+308 * p < gam:
                return _raise_overflow_error(function_52(), None)
        prefix = _div(-gam, 3.141592653589793 * p)
    else:
        gam = lgamma_4(v)
        p = (v + 1.0) * p + 0.6931471805599453
        prefix = gam - _log(3.141592653589793) - p
        if log_max_value() < prefix:
            prefix -= _log(4.4942328371557893e+307)
            scale = scale/4.4942328371557893e+307
            if log_max_value() < prefix:
                return _raise_overflow_error(function_52(), None)
        prefix = -_exp(prefix)
    s = bessel_y_derivative_small_z_series_term_a(v, x)
    max_iter = [1000000]
    result = sum_series_28(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::bessel_y_derivative_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    result *= prefix
    p = _pow(x/2.0, v - 1.0)/2.0
    if not need_logs:
        prefix = (tgamma_5(-v) * cos_pi(v) * p)/3.141592653589793
    else:
        sgn = [0]
        prefix = lgamma(-v, (sgn, 0)) + (v - 1.0) * _log(x/2.0) - 0.6931471805599453
        prefix = (_exp(prefix) * float(sgn[0]))/3.141592653589793
    s2 = bessel_y_derivative_small_z_series_term_b(v, x)
    max_iter[0] = 1000000
    b = sum_series_29(s2, 2.220446049250313e-16, (max_iter, 0))
    result += scale * prefix * b
    if scale * 1.7976931348623157e+308 < result:
        return _raise_overflow_error(function_52(), None)
    return _div(result, scale)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.cos_pi import cos_pi
from ...special_functions.gamma import lgamma, lgamma_4, tgamma_5
from ...tools.precision import log_max_value
from ...tools.series import sum_series_27, sum_series_28, sum_series_29
