"""hypergeometric_0F1

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/hypergeometric_0F1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class hypergeometric_0F1_cf():
    def __init__(self, b_, z_):
        self.b = b_
        self.z = z_
        self.k = -2
    def __call__(self):
        self.k += 1
        if self.k <= 0:
            return [_div(self.z, self.b), 1]
        return [_div(-self.z, float(self.k + 1) * (self.b + float(self.k))), 1.0 + _div(self.z, float(self.k + 1) * (self.b + float(self.k)))]
def hypergeometric_0F1_cf_imp(b, z, function):
    evaluator = hypergeometric_0F1_cf(b, z)
    max_iter = [1000000]
    cf = continued_fraction_b_2(evaluator, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations(function, max_iter[0])
    return cf
def hypergeometric_0F1_imp(b, z):
    function = 'boost::math::hypergeometric_0f1<%1%,%1%>(%1%, %1%)'
    if z == 0.0:
        return 1.0
    if b <= 0.0 and b == _floor(b):
        return _raise_pole_error(function, 'Evaluation of 0f1 with nonpositive integer b = %1%.', b)
    if z < -5.0 and b > -5.0:
        if abs(_div(z, b)) > float(2 if b > 0.0 and b <= 170.0 else 4):
            return hypergeometric_0F1_bessel(b, z)
        return hypergeometric_0F1_cf_imp(b, z, function)
    return hypergeometric_0F1_generic_series(b, z)
def hypergeometric_0F1(b, z):
    return checked_narrowing_cast(hypergeometric_0F1_imp(b, z), 'boost::math::hypergeometric_0F1<%1%>(%1%,%1%)')
def hypergeometric_0F1_2(b, z):
    return hypergeometric_0F1(b, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.detail.hypergeometric_0F1_bessel import hypergeometric_0F1_bessel
from ..special_functions.detail.hypergeometric_series import hypergeometric_0F1_generic_series
from ..tools.fraction import continued_fraction_b_2
