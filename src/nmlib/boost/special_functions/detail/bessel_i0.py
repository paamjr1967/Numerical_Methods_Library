"""bessel_i0

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2017 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/detail/bessel_i0.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_152 = [1.0, 0.24999999999999992, 0.027777777777778227, 0.001736111111110238, 6.944444444533525e-05, 1.9290123451321993e-06, 3.936759911025107e-08, 6.151186727044393e-10, 7.594070020589734e-12, 7.593897933698364e-14, 6.277677736362927e-16, 4.347097041532723e-18, 2.6341774269010917e-20, 1.1394303774482283e-22, 9.079269200856249e-25]
P_153 = [0.3989422804014251, 0.049867785060496196, 0.02805062339283126, 0.02922112251660479, 0.04442072994936595, 0.13097057460585673, -3.35052280231727, 233.02571158351472, -11336.635069717235, 424057.6743178673, -12315702.859569874, 280231938.15526754, -5018839997.137779, 70802924301.51091, -784261082124.8112, 6768257378540.966, -44903484969613.805, 224155239966959.0, -813426467865659.4, 2023910973916877.8, -3086757152953709.0, 2175875438638190.8]
P_154 = [0.3989422804014329, 0.04986778504914346, 0.02805063089165061, 0.029217909685391518, 0.04533712087625794]
def bessel_i0_imp(x):
    if x < 7.75:
        a = (x * x)/4.0
        return a * evaluate_polynomial_13(P_152, a) + 1.0
    if x < 500.0:
        return _div(_exp(x) * evaluate_polynomial_28(P_153, _div(1.0, x)), _sqrt(x))
    ex = _exp(x/2.0)
    result = _div(ex * evaluate_polynomial_3(P_154, _div(1.0, x)), _sqrt(x))
    result *= ex
    return result
def bessel_i0(x):
    return bessel_i0_imp(x)

# names of other modules; imported last because the modules refer to each other
from ...tools.rational import evaluate_polynomial_13, evaluate_polynomial_28, evaluate_polynomial_3
