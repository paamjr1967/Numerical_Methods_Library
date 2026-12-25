"""zeta

Copyright John Maddock 2007, 2014.

Translated from boost/math/special_functions/zeta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

function_83 = 'boost::math::zeta<%1%>'
results = [1.2020569031595942, 1.03692775514337, 1.008349277381923, 1.0020083928260821, 1.0004941886041194, 1.0001227133475785, 1.000030588236307, 1.0000076371976379, 1.0000019082127165, 1.0000004769329869, 1.000000119219926, 1.0000000298035034, 1.0000000074507118, 1.0000000018626598, 1.0000000004656628, 1.0000000001164155, 1.0000000000291038, 1.000000000007276, 1.000000000001819, 1.0000000000004547, 1.0000000000001137, 1.0000000000000284, 1.000000000000007, 1.0000000000000018, 1.0000000000000004, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
P_198 = [0.2433929443359375, -0.4909247051635357, 0.055761621477604675, -0.003209124988790859, 0.0004515345286457964, -9.332412703570615e-06]
Q_190 = [1.0, -0.27996033431034445, 0.04196762233099861, -0.00413421406552171, 0.00024978985622317937, -1.0185578841856403e-05]
P_199 = [0.5772156649015329, 0.24321064694010716, 0.04173646739882165, 0.003902520870728433, 0.0002496063671518772, 1.101084409767329e-05]
Q_191 = [1.0, 0.29520127712663174, 0.043460910607305496, 0.004349305820858264, 0.0002557842261404885, 1.0991819782396113e-05]
P_200 = [-0.053725830002359504, 0.04451634732923656, 0.012867767353451996, 0.0009754177045739176, 7.698751015736541e-05, 3.280325100003831e-06]
Q_192 = [1.0, 0.3338319455303405, 0.048779843129140764, 0.0047903970857355845, 0.00027077670395633634, 1.0695186753205734e-05, 2.3627662397497864e-08]
P_201 = [-2.497101906022594, -2.600133018094757, -0.9392604353771099, -0.13844861799574154, -0.007017212405498024, -2.2925731059489392e-05]
Q_193 = [1.0, 0.7060390259377451, 0.15739599649558628, 0.010611795097684508, -3.6910273311764616e-05, 4.9340956392759e-06, -2.3405548702528722e-07, 7.188337293654598e-09, -1.1292001134749475e-10]
P_202 = [-4.785580284951356, -1.8919736488197254, -0.21140713487441282, -0.0001892047582600767, 0.0011514092388917874, 6.399492042131645e-05, 1.393489324453249e-06]
Q_194 = [1.0, 0.24434533737818856, 0.008733707544922887, -0.0011759276533443448, -7.437436828999331e-05, -2.1750464515767985e-06, 4.710012640030765e-09, -8.333784406253855e-11, 6.998415452048457e-13]
P_203 = [-10.39489505733089, -2.858272196711067, -0.34772826653924577, -0.025115606465534634, -0.001194591734169687, -3.825293235079675e-05, -7.855236337967234e-07, -8.214657090954655e-09]
Q_195 = [1.0, 0.2081963335726719, 0.019568765731720502, 0.0011107963810248593, 4.0850774626603926e-05, 9.555611230656935e-07, 1.185071534740229e-08, 2.226094836273526e-15] + [0.0]*2
def zeta_imp_prec(s, sc):
    result = 0.0
    if s < 1.0:
        result = _div(evaluate_polynomial_4(P_198, sc), evaluate_polynomial_4(Q_190, sc))
        result -= 1.2433929443359375
        result += sc
        result = _div(result, sc)
    elif s <= 2.0:
        result = _div(evaluate_polynomial_4(P_199, -sc), evaluate_polynomial_4(Q_191, -sc))
        result += _div(1.0, -sc)
    elif s <= 4.0:
        result = _div(evaluate_polynomial_4(P_200, s - 2.0), evaluate_polynomial_5(Q_192, s - 2.0))
        result += 0.6986598968505859 + _div(1.0, -sc)
    elif s <= 7.0:
        result = _div(evaluate_polynomial_4(P_201, s - 4.0), evaluate_polynomial_8(Q_193, s - 4.0))
        result = 1.0 + _exp(result)
    elif s < 15.0:
        result = _div(evaluate_polynomial_5(P_202, s - 7.0), evaluate_polynomial_8(Q_194, s - 7.0))
        result = 1.0 + _exp(result)
    elif s < 36.0:
        result = _div(evaluate_polynomial_6(P_203, s - 15.0), evaluate_polynomial_7(Q_195, s - 15.0))
        result = 1.0 + _exp(result)
    else:
        result = 1.0 + _pow(2.0, -s)
    return result
def zeta_imp_odd_integer(s, _a):
    return 1.0 if s > 113 else results[_idiv(s - 3, 2)]
def zeta_imp(s, sc):
    if sc == 0.0:
        return _raise_pole_error(function_83, 'Evaluation of zeta function at pole %1%', s)
    result = 0.0
    if s > 53.0:
        return 1.0
    if _floor(s) == s:
        try:
            v = itrunc_3(s)
            if float(v) == s:
                if v < 0:
                    if -v & 1 == 0:
                        return 0.0
                    n = _idiv(-v + 1, 2)
                    if n <= 129:
                        return _div(float(-1 if (-v & 1) != 0 else 1) * unchecked_bernoulli_b2n(n & 0xffffffffffffffff), float(1 - v))
                else:
                    if v & 1 == 0:
                        if _idiv(v, 2) <= 129 and v <= 170:
                            return _div(float(-1 if (_idiv(v, 2) - 1 & 1) != 0 else 1) * _ldexp(1.0, v - 1) * _pow(3.141592653589793, float(v)) * unchecked_bernoulli_b2n(_idiv(v, 2) & 0xffffffffffffffff), unchecked_factorial(v & 0xffffffff))
                        return _div(float(-1 if (_idiv(v, 2) - 1 & 1) != 0 else 1) * _ldexp(1.0, v - 1) * _pow(3.141592653589793, float(v)) * bernoulli_b2n_2(_idiv(v, 2)), factorial(v & 0xffffffff))
                    return zeta_imp_odd_integer(v, sc)
        except _rounding_error:
            pass
        except _overflow_error:
            pass
    if abs(s) < 1.4901161193847656e-08:
        result = -0.5 - 0.9189385332046728 * s
    elif s < 0.0:
        s, sc = sc, s
        if _floor(sc/2.0) == sc/2.0:
            result = 0.0
        else:
            if s > 170.0:
                mult = sin_pi(0.5 * sc) * 2.0 * zeta_imp(s, sc)
                result = lgamma_4(s)
                result -= s * _log(6.283185307179586)
                if result > log_max_value():
                    return float(_sign(mult)) * _raise_overflow_error(function_83, None)
                result = _exp(result)
                if _div(1.7976931348623157e+308, abs(mult)) < result:
                    return float(_sign(mult)) * _raise_overflow_error(function_83, None)
                result *= mult
            else:
                result = sin_pi(0.5 * sc) * 2.0 * _pow(6.283185307179586, -s) * tgamma_5(s) * zeta_imp(s, sc)
    else:
        result = zeta_imp_prec(s, sc)
    return result
def zeta(s):
    return checked_narrowing_cast(zeta_imp(s, 1.0 - s), 'boost::math::zeta<%1%>(%1%)')
def zeta_2(s):
    return zeta(s)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.bernoulli import bernoulli_b2n_2
from ..special_functions.detail.unchecked_bernoulli import unchecked_bernoulli_b2n
from ..special_functions.detail.unchecked_factorial import unchecked_factorial
from ..special_functions.factorials import factorial
from ..special_functions.gamma import lgamma_4, tgamma_5
from ..special_functions.sin_pi import sin_pi
from ..special_functions.trunc import itrunc_3
from ..tools.precision import log_max_value
from ..tools.rational import evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_7, evaluate_polynomial_8
