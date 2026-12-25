"""bessel_jy_series

Copyright (c) 2011 John Maddock

Translated from boost/math/special_functions/detail/bessel_jy_series.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class bessel_j_small_z_series_term():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        self.mult *= -self.mult
        self.term = 1.0
    def __call__(self):
        r = self.term
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) + self.v))
        return r
def bessel_j_small_z_series(v, x):
    prefix = 0.0
    if v < 170.0:
        prefix = _div(_pow(x/2.0, v), tgamma_5(v + 1.0))
    else:
        prefix = v * _log(x/2.0) - lgamma_4(v + 1.0)
        prefix = _exp(prefix)
    if 0.0 == prefix:
        return prefix
    s = bessel_j_small_z_series_term(v, x)
    max_iter = [1000000]
    result = sum_series_31(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::bessel_j_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    return prefix * result
class bessel_y_small_z_series_term_a():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        self.mult *= -self.mult
        self.term = 1.0
    def __call__(self):
        r = self.term
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) - self.v))
        return r
class bessel_y_small_z_series_term_b():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        self.mult *= -self.mult
        self.term = 1.0
    def __call__(self):
        r = self.term
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (float(self.N) + self.v))
        return r
def bessel_y_small_z_series(v, x, pscale):
    function = 'bessel_y_small_z_series<%1%>(%1%,%1%)'
    prefix = 0.0
    gam = 0.0
    p = _log(x/2.0)
    scale = 1.0
    need_logs = v >= 170.0 or _div(log_max_value(), v) < abs(p)
    if not need_logs:
        gam = tgamma_5(v)
        p = _pow(x/2.0, v)
        if 1.7976931348623157e+308 * p < gam:
            scale = _div(scale, gam)
            gam = 1.0
        prefix = _div(-gam, 3.141592653589793 * p)
    else:
        gam = lgamma_4(v)
        p = v * p
        prefix = gam - _log(3.141592653589793) - p
        if log_max_value() < prefix:
            prefix -= _log(4.4942328371557893e+307)
            scale = scale/4.4942328371557893e+307
            if log_max_value() < prefix:
                return -_raise_overflow_error(function, None)
        prefix = -_exp(prefix)
    s = bessel_y_small_z_series_term_a(v, x)
    max_iter = [1000000]
    pscale[0][pscale[1]] = scale
    result = sum_series_37(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::bessel_y_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    result *= prefix
    if not need_logs:
        prefix = (tgamma_5(-v) * cos_pi(v) * p)/3.141592653589793
    else:
        sgn = [0]
        prefix = lgamma(-v, (sgn, 0)) + p
        prefix = (_exp(prefix) * float(sgn[0]))/3.141592653589793
    s2 = bessel_y_small_z_series_term_b(v, x)
    max_iter[0] = 1000000
    b = sum_series_38(s2, 2.220446049250313e-16, (max_iter, 0))
    result -= scale * prefix * b
    return result
def bessel_yn_small_z(n, z, scale):
    if n == 0:
        return 0.6366197723675814 * (_log(z/2.0) + 0.5772156649015329)
    if n == 1:
        return z/3.141592653589793 * _log(z/2.0) - _div(2.0, 3.141592653589793 * z) - z/6.283185307179586 * -0.15443132980306573
    if n == 2:
        return (z * z)/12.566370614359172 * _log(z/2.0) - _div(4.0, 3.141592653589793 * z * z) - (z * z)/25.132741228718345 * 0.34556867019693427
    p = _pow(z/2.0, n)
    result = -(factorial((n - 1) & 0xffffffff)/3.141592653589793)
    if p * 1.7976931348623157e+308 < abs(result):
        div = 2.2471164185778946e+307
        result = _div(result, div)
        scale[0][scale[1]] = _div(scale[0][scale[1]], div)
        if p * 1.7976931348623157e+308 < result:
            return -_raise_overflow_error('bessel_yn_small_z<%1%>(%1%,%1%)', None)
    return _div(result, p)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.cos_pi import cos_pi
from ...special_functions.factorials import factorial
from ...special_functions.gamma import lgamma, lgamma_4, tgamma_5
from ...tools.precision import log_max_value
from ...tools.series import sum_series_31, sum_series_37, sum_series_38
