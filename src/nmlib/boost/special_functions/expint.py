"""expint

Copyright John Maddock 2007.
Copyright Matt Borland 2024.

Translated from boost/math/special_functions/expint.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

P_179 = [2.986772243435986, 0.3563436187693774, 0.7808360762837308, 0.114670926327032, 0.049943477357651526, 0.007262245933412282, 0.001154782372278043, 0.0001164195236097652, 7.982963656792697e-06, 2.777056254402009e-07]
Q_171 = [1.0, -1.170904123654139, 0.6221510984601675, -0.1951147820694954, 0.039152343139296726, -0.005048001586637057, 0.0003890340074360654, -1.389725896017817e-05]
P_180 = [0.001393240861994028, -0.034992122182388875, -0.026409552075413484, -0.007612240030054764, -0.0024749620959214364, -0.00037488591794210025, -5.5408627202488183e-05, -3.964876489248045e-06]
Q_172 = [1.0, 0.7446255668232721, 0.32906109501176706, 0.10012862497731387, 0.022385109912850636, 0.0036533419074231666, 0.0004024534085124768, 2.6364963072025568e-05]
P_181 = [-0.008938910943569457, -0.048460773012713405, -0.06528104442222368, -0.04784475726473097, -0.02260592189237771, -0.007206036369174821, -0.0015594194703597204, -0.0002097500226602009, -1.386522003491826e-05]
Q_173 = [1.0, 1.970172140390612, 1.8623246504307316, 1.0960143709033752, 0.4388732857730889, 0.12253773197968611, 0.02334584782757693, 0.002781707691633037, 0.00015915028116610875]
P_182 = [-0.003561651489144476, -0.022993032035798232, -0.04498143504822779, -0.04537593830481934, -0.02720508372093807, -0.009944030598833508, -0.002075922678122917, -0.0001921780458577337, -1.131617847059114e-10]
Q_174 = [1.0, 2.8435440884014858, 3.6599610090072394, 2.750884643442931, 1.2985244073998399, 0.3832131985107945, 0.06511654554962813, 0.004880710775192278] + [0.0]*1
P_183 = [-0.013065338134765625, 0.19029710559486576, 94.73650945371972, -2516.3532367984426, 18932.0850014926, -38703.14313620567]
Q_175 = [1.0, 61.97335928494399, -2354.562113234202, 22329.14594898931, -70126.24514039657, 54738.28331477755, 8297.162963565184]
P_184 = [0.0865197248079398, 0.03209136653035592, -0.2450882166397615, -0.036803173625794376, -0.003991671060811133, -0.00011150779292119786]
Q_176 = [1.0, 0.3709138765939701, 0.05677067710420753, 0.004273476000171037, 0.00013104990079843468, -5.286110295202171e-07]
P_185 = [-1.2101319065772557e-19, -0.9999999999999988, -43.3058660811818, -724.5814827914625, -6046.825011271104, -27182.625446673395, -66598.26523454186, -86273.15677116495, -54844.45872264021, -14751.489578612845, -1185.4572031520104]
Q_177 = [1.0, 45.30586608118015, 809.1932149545503, 7417.376244546896, 38129.55944848185, 113057.05869159632, 192104.04779022798, 180329.4983805018, 86722.34034673347, 18455.412473772205, 1229.2078418240305, -0.776491285282331]
def expint_1_rational(z):
    result = 0.0
    if z <= 1.0:
        result = _div(evaluate_polynomial_4(P_184, z), evaluate_polynomial_4(Q_176, z))
        result += z - _log(z) - 0.6637353897094727
    elif z < -log_min_value():
        recip = _div(1.0, z)
        result = 1.0 + _div(evaluate_polynomial_9(P_185, recip), evaluate_polynomial_10(Q_177, recip))
        result *= _exp(-z) * recip
    else:
        result = 0.0
    return result
class expint_fraction():
    def __init__(self, n_, z_):
        self.b = float(n_) + z_
        self.i = -1
        self.n = n_
    def __call__(self):
        result = [-float(((self.i + 1) & 0xffffffff) * ((self.n + (self.i & 0xffffffff)) & 0xffffffff)), self.b]
        self.b += 2.0
        self.i += 1
        return result
def expint_as_fraction(n, z):
    max_iter = [1000000]
    f = expint_fraction(n, z)
    result = continued_fraction_b_5(f, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::expint_continued_fraction<%1%>(unsigned,%1%)', max_iter[0])
    terms = 2 * max_iter[0]
    result = float(n) + z + 2.0 * float(terms)
    for k in range(terms, 0, -1):
        result = float(n) + z + 2.0 * float((k - 1) & 0xffffffffffffffff) - _div(float(k) * float((n + k - 1) & 0xffffffffffffffff), result)
    result = _div(_exp(-z), result)
    return result
class expint_series():
    def __init__(self, k_, z_, x_k_, denom_, fact_):
        self.k = k_
        self.z = z_
        self.x_k = x_k_
        self.denom = denom_
        self.fact = fact_
    def __call__(self):
        self.x_k *= -self.z
        self.denom += 1.0
        self.fact *= float(_preinc((self.__dict__, 'k'), 1))
        return _div(self.x_k, self.denom * self.fact)
def expint_as_series(n, z):
    max_iter = [1000000]
    result = 0.0
    x_k = -1.0
    denom = 1.0 - float(n)
    fact = 1.0
    k = 0
    while k < (n - 1) & 0xffffffff:
        result += _div(x_k, denom * fact)
        denom += 1.0
        x_k *= -z
        fact *= float((k := k + 1))
    result += _div(_pow(-z, float((n - 1) & 0xffffffff)) * (digamma(float(n)) - _log(z)), fact)
    s = expint_series(k, z, x_k, denom, fact)
    result = sum_series_11(s, 2.220446049250313e-16, (max_iter, 0), result)
    check_series_iterations('boost::math::expint_series<%1%>(unsigned,%1%)', max_iter[0])
    return result
def expint_imp(n, z):
    function = 'boost::math::expint<%1%>(unsigned, %1%)'
    if z < 0.0:
        return _raise_domain_error(function, 'Function requires z >= 0 but got %1%.', z)
    if z == 0.0:
        return _raise_overflow_error(function, None) if n == 1 else _div(1.0, float((n - 1) & 0xffffffff))
    result = 0.0
    f = False
    if n < 3:
        f = z < 0.5
    else:
        f = z < _div(float((n - 2) & 0xffffffff), float((n - 1) & 0xffffffff))
    if n == 0:
        result = _div(_exp(-z), z)
    elif n == 1 and True:
        result = expint_1_rational(z)
    elif f:
        result = expint_as_series(n, z)
    else:
        result = expint_as_fraction(n, z)
    return result
def expint_i_imp(z):
    function = 'boost::math::expint<%1%>(%1%)'
    if z < 0.0:
        return -expint_imp(1, -z)
    if z == 0.0:
        return -_raise_overflow_error(function, None)
    result = 0.0
    if z <= 6.0:
        t = z/3.0 - 1.0
        result = _div(evaluate_polynomial_7(P_179, t), evaluate_polynomial_6(Q_171, t))
        t = z - 0.3725074107813666 - 1.3140183414386028e-17
        result *= t
        if abs(t) < 0.1:
            result += log1p(t/0.3725074107813666)
        else:
            result += _log(z/0.3725074107813666)
    elif z <= 10.0:
        t2 = z/2.0 - 4.0
        result = 1.1589851379394531 + _div(evaluate_polynomial_6(P_180, t2), evaluate_polynomial_6(Q_172, t2))
        result *= _div(_exp(z), z)
        result += z
    elif z <= 20.0:
        t3 = z/5.0 - 3.0
        result = 1.0869731903076172 + _div(evaluate_polynomial_8(P_181, t3), evaluate_polynomial_8(Q_173, t3))
        result *= _div(_exp(z), z)
        result += z
    elif z <= 40.0:
        t4 = z/10.0 - 3.0
        result = 1.0393753051757812 + _div(evaluate_polynomial_8(P_182, t4), evaluate_polynomial_8(Q_174, t4))
        result *= _div(_exp(z), z)
        result += z
    else:
        t5 = _div(1.0, z)
        result = 1.0130653381347656 + _div(evaluate_polynomial_4(P_183, t5), evaluate_polynomial_5(Q_175, t5))
        if z < 41.0:
            result *= _div(_exp(z), z)
        else:
            t5 = z - 40.0
            if t5 > log_max_value():
                result = _raise_overflow_error(function, None)
            else:
                result *= _div(_exp(z - 40.0), z)
                if result > 7.637237279200795e+290:
                    result = _raise_overflow_error(function, None)
                else:
                    result *= 2.3538526683702e+17
        result += z
    return result
def expint_forwarder(z):
    return checked_narrowing_cast(expint_i_imp(z), 'boost::math::expint<%1%>(%1%)')
def expint_forwarder_2(n, z):
    return expint(n, z)
def expint(n, z):
    return checked_narrowing_cast(expint_imp(n, z), 'boost::math::expint<%1%>(unsigned, %1%)')
def expint_2(z, u):
    return expint_forwarder_2(z, u)
def expint_3(z):
    return expint_forwarder(z)
def expint_4(z):
    return expint_3(z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.digamma import digamma
from ..special_functions.log1p import log1p
from ..tools.fraction import continued_fraction_b_5
from ..tools.precision import log_max_value, log_min_value
from ..tools.rational import evaluate_polynomial_10, evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_7, evaluate_polynomial_8, evaluate_polynomial_9
from ..tools.series import sum_series_11
