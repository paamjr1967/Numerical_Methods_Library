"""erf

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/erf.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

P_174 = [0.08343058921465318, -0.3381651344593609, -0.050999073514677744, -0.007727583458021333, -0.0003227801209646057]
Q_166 = [1.0, 0.455004033050794, 0.08752226001422525, 0.008585719250744061, 0.000370900071787748]
P_175 = [-0.09809059221628125, 0.17811466584112035, 0.19100369579677542, 0.08889003689678844, 0.01950490012512188, 0.0018042453829701423]
Q_167 = [1.0, 1.8475907098300222, 1.4262800484551132, 0.5780528048899024, 0.12385097467900864, 0.011338523357700142, 3.3751147248309467e-06]
P_176 = [-0.024350047620769845, 0.03865403750357072, 0.04394818964209516, 0.017567943631180208, 0.0032396240629084215, 0.00023583911559688073]
Q_168 = [1.0, 1.5399149494855244, 0.9824037091579202, 0.3257329247824444, 0.05639218374204782, 0.004103697239789046]
P_177 = [0.0029527671653097167, 0.013738442589635533, 0.008408076155555853, 0.0021282562091461863, 0.00025026996154479465, 1.1321240664884757e-05]
Q_169 = [1.0, 1.0421781416693843, 0.4425976594815631, 0.09584927263010615, 0.010598290648487654, 0.00047941126952171447]
P_178 = [0.006280571706269649, 0.01753898340524933, -0.21265225287280423, -0.68771768115365, -2.5518551727311523, -3.2272945176414374, -2.817540111451338]
Q_170 = [1.0, 2.792577509805753, 11.056723792780016, 15.930646027911795, 22.93673765228806, 13.506417019180288, 5.484091822386417]
def erf_imp(z, invert):
    if _isnan(z):
        return _raise_domain_error('boost::math::erf<%1%>(%1%)', 'Expected a finite argument but got %1%', z)
    prefix_multiplier = 1
    prefix_adder = 0
    if z < 0.0:
        z = -z
        if not invert:
            prefix_multiplier = -1
        elif z > 0.5:
            prefix_adder = 2
            prefix_multiplier = -1
        else:
            invert = False
            prefix_adder = 1
    result = 0.0
    if z < 0.5:
        if z < 1e-10:
            if z == 0.0:
                result = 0.0
            else:
                result = z * 1.125 + z * 0.0033791670955125737
        else:
            zz = z * z
            result = z * (1.0449485778808594 + _div(evaluate_polynomial_3(P_174, zz), evaluate_polynomial_3(Q_166, zz)))
    elif z < 28.0 if invert else z < 5.929999828338623:
        invert = not invert
        if z < 1.5:
            result = 0.40593576431274414 + _div(evaluate_polynomial_4(P_175, z - 0.5), evaluate_polynomial_5(Q_167, z - 0.5))
            result *= _div(_exp(-z * z), z)
        elif z < 2.5:
            result = 0.5067281723022461 + _div(evaluate_polynomial_4(P_176, z - 1.5), evaluate_polynomial_4(Q_168, z - 1.5))
            hi = 0.0
            lo = 0.0
            expon = [0]
            hi = _floor(_ldexp(_frexp(z, (expon, 0)), 26))
            hi = _ldexp(hi, expon[0] - 26)
            lo = z - hi
            sq = z * z
            err_sqr = hi * hi - sq + 2.0 * hi * lo + lo * lo
            result *= _div(_exp(-sq) * _exp(-err_sqr), z)
        elif z < 4.5:
            result = 0.5405750274658203 + _div(evaluate_polynomial_4(P_177, z - 3.5), evaluate_polynomial_4(Q_169, z - 3.5))
            hi2 = 0.0
            lo2 = 0.0
            expon2 = [0]
            hi2 = _floor(_ldexp(_frexp(z, (expon2, 0)), 26))
            hi2 = _ldexp(hi2, expon2[0] - 26)
            lo2 = z - hi2
            sq2 = z * z
            err_sqr2 = hi2 * hi2 - sq2 + 2.0 * hi2 * lo2 + lo2 * lo2
            result *= _div(_exp(-sq2) * _exp(-err_sqr2), z)
        else:
            result = 0.5579090118408203 + _div(evaluate_polynomial_5(P_178, _div(1.0, z)), evaluate_polynomial_5(Q_170, _div(1.0, z)))
            hi3 = 0.0
            lo3 = 0.0
            expon3 = [0]
            hi3 = _floor(_ldexp(_frexp(z, (expon3, 0)), 26))
            hi3 = _ldexp(hi3, expon3[0] - 26)
            lo3 = z - hi3
            sq3 = z * z
            err_sqr3 = hi3 * hi3 - sq3 + 2.0 * hi3 * lo3 + lo3 * lo3
            result *= _div(_exp(-sq3) * _exp(-err_sqr3), z)
    else:
        result = 0.0
        invert = not invert
    if invert:
        prefix_adder += prefix_multiplier * 1
        prefix_multiplier = -prefix_multiplier
    return float(prefix_adder) + float(prefix_multiplier) * result
def erf(z):
    return checked_narrowing_cast(erf_imp(z, False), 'boost::math::erf<%1%>(%1%, %1%)')
def erfc(z):
    return checked_narrowing_cast(erf_imp(z, True), 'boost::math::erfc<%1%>(%1%, %1%)')
def erf_2(z):
    return erf(z)
def erfc_2(z):
    return erfc(z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..tools.rational import evaluate_polynomial_3, evaluate_polynomial_4, evaluate_polynomial_5
