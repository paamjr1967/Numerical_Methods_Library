"""bessel_k1

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2017 John Maddock

Translated from boost/math/special_functions/detail/bessel_k1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_160 = [-0.0036213795344035024, 0.007118420874903303, 1.003025602566143e-05, 1.7723108538104081e-06]
Q_153 = [1.0, -0.048041479442904385, 0.0009859726419344165, -8.911968593970703e-06]
P2_4 = [-0.3079657578292062, -0.07809297036730749, -0.0027061934375405164, -2.4954952222907202e-05]
Q2_3 = [1.0, -0.02363168364121631, 0.00026452457752596274, -1.4974961800416278e-06]
P_161 = [-0.1970280410292263, -2.3240896154808763, -7.982697845076999, -2.399684107742216, 32.83140437808587, 56.771376115849606, 33.090778846650984, 6.625822889337398, 0.3088518406452867]
Q_154 = [1.0, 14.181140929882611, 73.59794663175565, 177.82179393708086, 211.01450159870598, 119.42526295106445, 28.84480643024476, 2.2791292710413975, 0.025035818695347867]
def bessel_k1_imp(x):
    if x <= 1.0:
        a = (x * x)/4.0
        a = (((evaluate_rational_7(P_160, Q_153, a) + 0.08695471286773682) * a * a + a/2.0 + 1.0) * x)/2.0
        return evaluate_rational_7(P2_4, Q2_3, x * x) * x + _div(1.0, x) + _log(x) * a
    if x < log_max_value():
        return _div((evaluate_rational_2(P_161, Q_154, _div(1.0, x)) + 1.4503421783447266) * _exp(-x), _sqrt(x))
    ex = _exp((-x)/2.0)
    return _div((evaluate_rational_2(P_161, Q_154, _div(1.0, x)) + 1.4503421783447266) * ex, _sqrt(x)) * ex
def bessel_k1(x):
    return bessel_k1_imp(x)

# names of other modules; imported last because the modules refer to each other
from ...tools.precision import log_max_value
from ...tools.rational import evaluate_rational_2, evaluate_rational_7
