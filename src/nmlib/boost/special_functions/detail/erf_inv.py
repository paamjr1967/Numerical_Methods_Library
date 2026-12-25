"""erf_inv

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/detail/erf_inv.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_162 = [-0.0005087819496582806, -0.008368748197417368, 0.03348066254097446, -0.012692614766297404, -0.03656379714117627, 0.02198786811111689, 0.008226878746769157, -0.005387729650712429]
Q_155 = [1.0, -0.9700050433032906, -1.5657455823417585, 1.5622155839842302, 0.662328840472003, -0.7122890234154284, -0.05273963823400997, 0.07952836873415717, -0.0023339375937419, 0.0008862163904564247]
P_163 = [-0.20243350835593876, 0.10526468069939171, 8.3705032834312, 17.644729840837403, -18.851064805871424, -44.6382324441787, 17.445385985570866, 21.12946554483405, -3.6719225470772936]
Q_156 = [1.0, 6.242641248542475, 3.971343795334387, -28.66081804998, -20.14326346804852, 48.560921310873994, 10.826866735546016, -22.643693341313973, 1.7211476576120028]
P_164 = [-0.1311027816799519, -0.16379404719331705, 0.11703015634199525, 0.38707973897260434, 0.3377855389120359, 0.14286953440815717, 0.029015791000532906, 0.0021455899538880526, -6.794655751811263e-07, 2.8522533178221704e-08, -6.81149956853777e-10]
Q_157 = [1.0, 3.4662540724256723, 5.381683457070069, 4.778465929458438, 2.5930192162362027, 0.848854343457902, 0.15226433829533179, 0.011059242293464892]
P_165 = [-0.0350353787183178, -0.0022242652921344794, 0.018557330651423107, 0.009508047013259196, 0.0018712349281955923, 0.00015754461742496055, 4.60469890584318e-06, -2.304047769118826e-10, 2.6633922742578204e-12]
Q_158 = [1.0, 1.3653349817554064, 0.7620591645536234, 0.22009110576413124, 0.03415891436709477, 0.00263861676657016, 7.646752923027944e-05]
P_166 = [-0.016743100507663373, -0.0011295143874558028, 0.001056288621524929, 0.00020938631748758808, 1.4962478375834237e-05, 4.4969678992770644e-07, 4.625961635228786e-09, -2.811287356288318e-14, 9.905570997331033e-17]
Q_159 = [1.0, 0.5914293448864175, 0.1381518657490833, 0.016074608709367652, 0.0009640118070051656, 2.7533547476472603e-05, 2.82243172016108e-07]
P_167 = [-0.002497821279189813, -7.79190719229054e-06, 2.5472303741302746e-05, 1.6239777734251093e-06, 3.963410113048012e-08, 4.116328311909442e-10, 1.4559628671867504e-12, -1.1676501239718427e-18]
Q_160 = [1.0, 0.2071231122144225, 0.01694108381209759, 0.0006905382656226846, 1.4500735981823264e-05, 1.4443775662814415e-07, 5.097612765997785e-10]
P_168 = [-0.0005390429110190785, -2.8398759004727723e-07, 8.994651148922914e-07, 2.2934585926592085e-08, 2.2556144486350015e-10, 9.478466275030226e-13, 1.3588013010892486e-15, -3.4889039339994887e-22]
Q_161 = [1.0, 0.08457462340018994, 0.002820929847262647, 4.682929219408942e-05, 3.999688121938621e-07, 1.6180929088790448e-09, 2.315586083102596e-12]
def erf_inv_imp(p, q):
    result = 0.0
    if p <= 0.5:
        g = p * (p + 10.0)
        r = _div(evaluate_polynomial_6(P_162, p), evaluate_polynomial_7(Q_155, p))
        result = g * 0.08913147449493408 + g * r
    elif q >= 0.25:
        g2 = _sqrt(-2.0 * _log(q))
        xs = q - 0.25
        r2 = _div(evaluate_polynomial_8(P_163, xs), evaluate_polynomial_8(Q_156, xs))
        result = _div(g2, 2.249481201171875 + r2)
    else:
        x = _sqrt(-_log(q))
        if x < 3.0:
            xs2 = x - 1.125
            R = _div(evaluate_polynomial_9(P_164, xs2), evaluate_polynomial_6(Q_157, xs2))
            result = 0.807220458984375 * x + R * x
        elif x < 6.0:
            xs3 = x - 3.0
            R2 = _div(evaluate_polynomial_8(P_165, xs3), evaluate_polynomial_5(Q_158, xs3))
            result = 0.9399557113647461 * x + R2 * x
        elif x < 18.0:
            xs4 = x - 6.0
            R3 = _div(evaluate_polynomial_8(P_166, xs4), evaluate_polynomial_5(Q_159, xs4))
            result = 0.9836282730102539 * x + R3 * x
        elif x < 44.0:
            xs5 = x - 18.0
            R4 = _div(evaluate_polynomial_6(P_167, xs5), evaluate_polynomial_5(Q_160, xs5))
            result = 0.9971456527709961 * x + R4 * x
        else:
            xs6 = x - 44.0
            R5 = _div(evaluate_polynomial_6(P_168, xs6), evaluate_polynomial_5(Q_161, xs6))
            result = 0.9994134902954102 * x + R5 * x
    return result
def erfc_inv(z):
    function = 'boost::math::erfc_inv<%1%>(%1%, %1%)'
    if z < 0.0 or z > 2.0:
        return _raise_domain_error(function, 'Argument outside range [0,2] in inverse erfc function (got p=%1%).', z)
    if z == 0.0:
        return _raise_overflow_error(function, None)
    if z == 2.0:
        return -_raise_overflow_error(function, None)
    p = 0.0
    q = 0.0
    s = 0.0
    if z > 1.0:
        q = 2.0 - z
        p = 1.0 - q
        s = -1.0
    else:
        p = 1.0 - z
        q = z
        s = 1.0
    return s * checked_narrowing_cast(erf_inv_imp(p, q), function)
def erfc_inv_2(z):
    function = 'boost::math::erfc_inv<%1%>(%1%, %1%)'
    if z < 0.0 or z > 2.0:
        return _raise_domain_error(function, 'Argument outside range [0,2] in inverse erfc function (got p=%1%).', z)
    if z == 0.0:
        return _inf
    if z == 2.0:
        return -_inf
    p = 0.0
    q = 0.0
    s = 0.0
    if z > 1.0:
        q = 2.0 - z
        p = 1.0 - q
        s = -1.0
    else:
        p = 1.0 - z
        q = z
        s = 1.0
    return s * checked_narrowing_cast_3(erf_inv_imp(p, q), function)
def erf_inv(z):
    function = 'boost::math::erf_inv<%1%>(%1%, %1%)'
    if z < -1.0 or z > 1.0:
        return _raise_domain_error(function, 'Argument outside range [-1, 1] in inverse erf function (got p=%1%).', z)
    if z == 1.0:
        return _raise_overflow_error(function, None)
    if z == -1.0:
        return -_raise_overflow_error(function, None)
    if z == 0.0:
        return 0.0
    p = 0.0
    q = 0.0
    s = 0.0
    if z < 0.0:
        p = -z
        q = 1.0 - p
        s = -1.0
    else:
        p = z
        q = 1.0 - z
        s = 1.0
    return s * checked_narrowing_cast(erf_inv_imp(p, q), function)
def erfc_inv_3(z):
    return erfc_inv(z)
def erf_inv_2(z):
    return erf_inv(z)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import checked_narrowing_cast, checked_narrowing_cast_3
from ...tools.rational import evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_7, evaluate_polynomial_8, evaluate_polynomial_9
