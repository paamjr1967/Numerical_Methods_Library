"""ellint_1

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2006 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_f_imp(phi, k, one_minus_k2):
    function = 'boost::math::ellint_f<%1%>(%1%,%1%)'
    invert = False
    if phi < 0.0:
        phi = abs(phi)
        invert = True
    result = 0.0
    if phi >= 1.7976931348623157e+308:
        result = _raise_overflow_error(function, None)
    elif phi > 4503599627370496.0:
        result = (2.0 * phi * ellint_k_imp(k, one_minus_k2))/3.141592653589793
    else:
        rphi = fmod_workaround(phi, 1.5707963267948966)
        m = round__3((phi - rphi)/1.5707963267948966)
        s = 1
        if fmod_workaround(m, 2.0) > 0.5:
            m += 1.0
            s = -1
            rphi = 1.5707963267948966 - rphi
        sinp = _sin(rphi)
        sinp *= sinp
        if sinp * k * k >= 1.0:
            return _raise_domain_error(function, 'Got k^2 * sin^2(phi) = %1%, but the function requires this < 1', sinp * k * k)
        cosp = _cos(rphi)
        cosp *= cosp
        if sinp > 2.2250738585072014e-308:
            c = _div(1.0, sinp)
            c_minus_one = _div(cosp, sinp)
            arg2 = 0.0
            if k != 0.0:
                cross = abs(_div(c, k * k))
                if cross > 0.8999999761581421 and cross < 1.100000023841858:
                    arg2 = c_minus_one + one_minus_k2
                else:
                    arg2 = c - k * k
            else:
                arg2 = c
            result = float(s) * ellint_rf_imp(c_minus_one, arg2, c)
        else:
            result = float(s) * _sin(rphi)
        if m != 0.0:
            result += m * ellint_k_imp(k, one_minus_k2)
    return -result if invert else result
def ellint_f_imp_2(phi, k):
    return ellint_f_imp(phi, k, 1.0 - k * k)
def ellint_k_imp(k, one_minus_k2):
    function = 'boost::math::ellint_k<%1%>(%1%)'
    if abs(k) > 1.0:
        return _raise_domain_error(function, 'Got k = %1%, function requires |k| <= 1', k)
    if abs(k) == 1.0:
        return _raise_overflow_error(function, None)
    x = 0.0
    z = 1.0
    value = ellint_rf_imp(x, one_minus_k2, z)
    return value
def ellint_k_imp_2(k):
    return ellint_k_imp(k, 1.0 - k * k)
def ellint_k_imp_3(k):
    m = k * k
    _t1 = _i32(m * 20.0)
    if _t1 in (0, 1):
        coef = [1.5910034537907922, 0.41600074399178694, 0.24579151426410342, 0.17948148291490615, 0.14455605708755515, 0.12320099331242772, 0.10893881157429353, 0.09885340987159291, 0.09143962920174975, 0.0858425915954139, 0.08154111871830322, 0.07819965681125648]
        return evaluate_polynomial_10(coef, m - 0.05)
    elif _t1 in (2, 3):
        coef2 = [1.63525673226458, 0.4711906261487323, 0.3097284108314996, 0.2522083117731357, 0.22672562321968465, 0.21577444672958598, 0.21310877187734892, 0.21602912460518828, 0.2232558316330579, 0.23418050129420992, 0.24855768297226408, 0.26636380989261754]
        return evaluate_polynomial_10(coef2, m - 0.15)
    elif _t1 in (4, 5):
        coef3 = [1.685750354812596, 0.5417318486132803, 0.40152443839069024, 0.3696424734208891, 0.37606071535458363, 0.4052358870851259, 0.45329438175399905, 0.5205189476511842, 0.609426039204995, 0.7242635222829089, 0.8710138477098124, 1.057652872753547]
        return evaluate_polynomial_10(coef3, m - 0.25)
    elif _t1 in (6, 7):
        coef4 = [1.7443505972256133, 0.6348642753719353, 0.5398425641644455, 0.5718927051937874, 0.6702951362654062, 0.8325865900109772, 1.0738574482479333, 1.4220914606754977, 1.9203871834023047, 2.6325525483316543, 3.6521097473190394, 5.115867135558866, 7.224080007363877]
        return evaluate_polynomial_11(coef4, m - 0.35)
    elif _t1 in (8, 9):
        coef5 = [1.8138839368169826, 0.7631632457005573, 0.7619286053215958, 0.9510746536684279, 1.315180671703161, 1.9285606934774109, 2.9375093425313787, 4.594894405442878, 7.33007122188172, 11.871512597425301, 19.45851374822938, 32.20638657246427, 53.73749198700555, 90.27388602941]
        return evaluate_polynomial_12(coef5, m - 0.45)
    elif _t1 in (10, 11):
        coef6 = [1.8989249102715535, 0.9505217946182445, 1.1510775899590158, 1.7502391069863006, 2.952676812636875, 5.285800396121451, 9.83248571665998, 18.787148683275596, 36.61468615273698, 72.45292395127771, 145.1079577347069, 293.4786396308497, 598.385181505501, 1228.4200130758634, 2536.5297553827645]
        return evaluate_polynomial_13(coef6, m - 0.55)
    elif _t1 in (12, 13):
        coef7 = [2.0075983984243764, 1.2484572312123474, 1.9262346570764797, 3.7512896400875877, 8.119944554932045, 18.665721308735552, 44.603924842914374, 109.50920543094983, 274.2779548232414, 697.5598008606327, 1795.7160145002472, 4668.38171679039, 12235.762468136643, 32290.17809718321, 85713.07608195965, 228672.1890493117, 612757.2711915852]
        return evaluate_polynomial_14(coef7, m - 0.65)
    elif _t1 in (14, 15):
        coef8 = [2.1565156474996434, 1.7918056418494632, 3.8267512874657132, 10.386724683637972, 31.403314054680703, 100.92370394986955, 337.3268282632273, 1158.7079305678278, 4060.9907421936323, 14454.001840343448, 52076.661075994045, 189493.65914621568, 695184.5762413896, 2567994.048255285, 9541921.966748387, 35634927.44218076, 133669298.46120408, 503352186.68662846, 1901975729.53866, 7208915015.330104]
        return evaluate_polynomial_15(coef8, m - 0.75)
    elif _t1 == 16:
        coef9 = [2.3181226217125106, 2.6169201502912327, 7.897935075731356, 30.502397154466724, 131.48693655235286, 602.9847637356492, 2877.024617809973, 14110.519919151804, 70621.4408815654, 358977.266582531, 1847238.2637239718, 9600515.416049214, 50307677.08502367, 265444188.6527128, 1408862325.0287027, 7515687935.373775]
        return evaluate_polynomial_16(coef9, m - 0.825)
    elif _t1 == 17:
        coef10 = [2.473596173751344, 3.727624244118099, 15.607393035549306, 84.12850842805888, 506.98181970406137, 3252.2770581451236, 21713.242419574344, 149037.04518909327, 1043999.3310899908, 7427974.817042039, 53503839.67558661, 389249886.99487084, 2855288351.1008105, 21090077038.76684, 156699833947.7902, 1170222242422.44, 8777948323668.9375, 66101242752484.95, 499488053713388.8, 3.7859743397240296e+16]
        return evaluate_polynomial_15(coef10, m - 0.875)
    else:
        return ellint_k_imp_2(k)
def ellint_1(k):
    return checked_narrowing_cast(ellint_k_imp_3(k), 'boost::math::ellint_1<%1%>(%1%)')
def ellint_1_2(k, phi):
    return ellint_1_3(k, phi)
def ellint_1_3(k, phi):
    return checked_narrowing_cast(ellint_f_imp_2(phi, k), 'boost::math::ellint_1<%1%>(%1%,%1%)')
def ellint_1_4(k, phi):
    return ellint_1_2(k, phi)
def ellint_1_5(k):
    return ellint_1(k)
def ellint_1_6(k):
    return ellint_1_5(k)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.round import round__3
from ..tools.rational import evaluate_polynomial_10, evaluate_polynomial_11, evaluate_polynomial_12, evaluate_polynomial_13, evaluate_polynomial_14, evaluate_polynomial_15, evaluate_polynomial_16
from ..tools.workaround import fmod_workaround
