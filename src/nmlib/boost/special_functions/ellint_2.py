"""ellint_2

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2006 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_2.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_e_imp(phi, k):
    invert = False
    if phi == 0.0:
        return 0.0
    if phi < 0.0:
        phi = abs(phi)
        invert = True
    result = 0.0
    if phi >= 1.7976931348623157e+308:
        result = _raise_overflow_error('boost::math::ellint_e<%1%>(%1%,%1%)', None)
    elif phi > 4503599627370496.0:
        result = (2.0 * phi * ellint_e_imp_3(k))/3.141592653589793
    else:
        if k == 0.0:
            return -phi if invert else phi
        if abs(k) == 1.0:
            m = round__3(phi/3.141592653589793)
            remains = phi - m * 3.141592653589793
            value = 2.0 * m + _sin(remains)
            return -value if invert else value
        rphi = fmod_workaround(phi, 1.5707963267948966)
        m2 = round__3((phi - rphi)/1.5707963267948966)
        s = 1
        if fmod_workaround(m2, 2.0) > 0.5:
            m2 += 1.0
            s = -1
            rphi = 1.5707963267948966 - rphi
        k2 = k * k
        if (pow__24(rphi) * k2)/6.0 <= 2.220446049250313e-16 * abs(rphi):
            result = float(s) * rphi
        else:
            sinp = _sin(rphi)
            if k2 * sinp * sinp >= 1.0:
                return _raise_domain_error('boost::math::ellint_2<%1%>(%1%, %1%)', 'The parameter k is out of range, got k = %1%', k)
            cosp = _cos(rphi)
            c = _div(1.0, sinp * sinp)
            cm1 = _div(cosp * cosp, sinp * sinp)
            k2m1 = (1.0 - abs(k)) * (1.0 + abs(k))
            cmk2 = cm1 + k2m1
            result = float(s) * (k2m1 * ellint_rf_imp(cm1, cmk2, c) + (k2 * k2m1 * ellint_rd(cm1, c, cmk2))/3.0 + k2 * _sqrt(_div(cm1, c * cmk2)))
        if m2 != 0.0:
            result += m2 * ellint_e_imp_3(k)
    return -result if invert else result
def ellint_e_imp_2(k):
    if abs(k) > 1.0:
        return _raise_domain_error('boost::math::ellint_e<%1%>(%1%)', 'Got k = %1%, function requires |k| <= 1', k)
    if abs(k) == 1.0:
        return 1.0
    x = 0.0
    t = k * k
    y = 1.0 - t
    z = 1.0
    value = 2.0 * ellint_rg_imp(x, y, z)
    return value
def ellint_e_imp_3(k):
    m = k * k
    _t1 = _i32(20.0 * m)
    if _t1 in (0, 1):
        coef = [1.5509733517804722, -0.4003010201031985, -0.07849861944294194, -0.034318853117591995, -0.0197180433173655, -0.01305950773199331, -0.009442372874146548, -0.007246728512402157, -0.00580742401295609, -0.004809187786009338, -0.00408639923325515]
        return evaluate_polynomial_9(coef, m - 0.05)
    elif _t1 in (2, 3):
        coef2 = [1.5101218320928198, -0.41711633390586755, -0.09012382040477457, -0.04372994401908431, -0.027965493064761784, -0.020644781177568104, -0.016650786739707237, -0.01426196082884252, -0.012759847429264804, -0.011799303775587354, -0.011197445703074968]
        return evaluate_polynomial_9(coef2, m - 0.15)
    elif _t1 in (4, 5):
        coef3 = [1.4674622093394272, -0.43657629094633776, -0.10515555766694255, -0.05737184359324173, -0.04139162772734022, -0.03452772850528084, -0.031495443512532785, -0.030527000890325277, -0.0309169840192389, -0.03237139531475812, -0.03478996038640416]
        return evaluate_polynomial_9(coef3, m - 0.25)
    elif _t1 in (6, 7):
        coef4 = [1.4226911334908792, -0.4595135196210487, -0.12525053982206188, -0.07813854509440948, -0.06471427847205, -0.06208433913173031, -0.06519703281557247, -0.07279389536257878, -0.084959075171781, -0.102539850131046, -0.12705358515769605, -0.1607911206912746]
        return evaluate_polynomial_10(coef4, m - 0.35)
    elif _t1 in (8, 9):
        coef5 = [1.3754019718711163, -0.4872021832731848, -0.15331170134854022, -0.11184944491702783, -0.10884095252313576, -0.12295422312026907, -0.15221716396203505, -0.20049532364269734, -0.27617433306775174, -0.39351311430437586, -0.5757544060278792, -0.8605232357272398, -1.3088332057585401]
        return evaluate_polynomial_11(coef5, m - 0.45)
    elif _t1 in (10, 11):
        coef6 = [1.3250244979582302, -0.5217276475575667, -0.19490643048212622, -0.17162372682201127, -0.20275465292641914, -0.27879895311853475, -0.42069845728100574, -0.675948400853106, -1.1363431218392293, -1.9767211439543984, -3.5316967730957227, -6.446753640156048, -11.97703130208884]
        return evaluate_polynomial_11(coef6, m - 0.55)
    elif _t1 in (12, 13):
        coef7 = [1.2707074796501499, -0.5668391682878666, -0.2621607934324926, -0.2922441735330774, -0.4403978408504232, -0.7749476413813975, -1.498870837987561, -3.089708310445187, -6.6675959033810015, -14.89436036517319, -34.18120574251449, -80.15895841905397, -191.34894807629848, -463.5938853480342, -1137.38082216936]
        return evaluate_polynomial_13(coef7, m - 0.65)
    elif _t1 in (14, 15):
        coef8 = [1.2110560275684594, -0.6303064132874558, -0.38716640952066916, -0.5922782353119346, -1.23755558451305, -3.0320566617452474, -8.18168822157359, -23.55507217389693, -71.04099935893065, -221.879685319235, -712.1364793277636, -2336.1253314403966, -7801.945954775964, -26448.19586059192, -90799.48341621365, -315126.04064491636, -1104011.3443115912]
        return evaluate_polynomial_14(coef8, m - 0.75)
    elif _t1 == 16:
        coef9 = [1.1613071521962828, -0.7011002845552895, -0.5805514744654373, -1.2436930610777865, -3.679383613496635, -12.815909243378957, -49.25672530759985, -202.18187354340904, -869.8602699308701, -3877.0058473132895, -17761.7071017094, -83182.69029154233, -396650.4505013548, -1920033.4136826345]
        return evaluate_polynomial_12(coef9, m - 0.825)
    elif _t1 == 17:
        coef10 = [1.1246173251197522, -0.7708450563609095, -0.8447940536449113, -2.4900973094503946, -10.239717411543843, -49.7490054655148, -267.09866751957054, -1532.66588382523, -9222.313478526092, -57502.51612140314, -368596.11674161063, -2415611.0887010912, -16120097.815816568, -109209938.52030899, -749380758.1942496, -5198725846.725541, -36409256888.1214]
        return evaluate_polynomial_14(coef10, m - 0.875)
    else:
        return ellint_e_imp_2(k)
def ellint_2(k):
    return checked_narrowing_cast(ellint_e_imp_3(k), 'boost::math::ellint_2<%1%>(%1%)')
def ellint_2_2(k, phi):
    return ellint_2_5(k, phi)
def ellint_2_3(k, phi):
    return ellint_2_2(k, phi)
def ellint_2_4(k):
    return ellint_2(k)
def ellint_2_5(k, phi):
    return checked_narrowing_cast(ellint_e_imp(phi, k), 'boost::math::ellint_2<%1%>(%1%,%1%)')
def ellint_2_6(k):
    return ellint_2_4(k)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_rd import ellint_rd
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.ellint_rg import ellint_rg_imp
from ..special_functions.pow import pow__24
from ..special_functions.round import round__3
from ..tools.rational import evaluate_polynomial_10, evaluate_polynomial_11, evaluate_polynomial_12, evaluate_polynomial_13, evaluate_polynomial_14, evaluate_polynomial_9
from ..tools.workaround import fmod_workaround
