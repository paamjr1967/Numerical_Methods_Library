"""bessel_k0

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2017 John Maddock

Translated from boost/math/special_functions/detail/bessel_k0.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_158 = [-0.13725090026855463, 0.2574916117833313, 0.013954746021468694, 0.0005445476986653927, 7.125159422136622e-06]
Q_151 = [1.0, -0.054583334380177886, 0.0012910528169752513, -1.3676539469785865e-05]
P2_3 = [0.11593151565841245, 0.27898287891460316, 0.02524892993216122, 0.0008460350907213638, 1.4914719243096176e-05, 1.6271068924220885e-07, 1.208266102392756e-09, 6.611686391749704e-12]
P_159 = [0.25331413731550023, 3.6283421339845954, 18.68441889406606, 43.062439810634125, 44.24116209627428, 15.620953393562205, -1.8101389782294108, -1.4142379942699959, -0.09369168119754924]
Q_152 = [1.0, 14.941946948799083, 82.65296455388554, 216.2779506621867, 284.51451551842223, 185.1714491916335, 54.865407174397234, 6.1180758376289575, 0.1586261269326235]
def bessel_k0_imp(x):
    if x <= 1.0:
        a = (x * x)/4.0
        a = (_div(evaluate_polynomial_3(P_158, a), evaluate_polynomial_17(Q_151, a)) + 1.1372509002685547) * a + 1.0
        return evaluate_polynomial_6(P2_3, x * x) - _log(x) * a
    if x < log_max_value():
        return _div((evaluate_rational_2(P_159, Q_152, _div(1.0, x)) + 1.0) * _exp(-x), _sqrt(x))
    ex = _exp((-x)/2.0)
    return _div((evaluate_rational_2(P_159, Q_152, _div(1.0, x)) + 1.0) * ex, _sqrt(x)) * ex
def bessel_k0(x):
    return bessel_k0_imp(x)

# names of other modules; imported last because the modules refer to each other
from ...tools.precision import log_max_value
from ...tools.rational import evaluate_polynomial_17, evaluate_polynomial_3, evaluate_polynomial_6, evaluate_rational_2
