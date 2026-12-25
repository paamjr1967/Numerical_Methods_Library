"""heuman_lambda

Copyright (c) 2015 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/heuman_lambda.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def heuman_lambda_imp(phi, k):
    function = 'boost::math::heuman_lambda<%1%>(%1%, %1%)'
    if abs(k) > 1.0:
        return _raise_domain_error(function, 'We require |k| <= 1 but got k = %1%', k)
    result = 0.0
    sinp = _sin(phi)
    cosp = _cos(phi)
    k2 = k * k
    kp = 1.0 - k2
    c2 = cosp * cosp
    delta2 = k2 + kp * c2
    delta = _sqrt(delta2)
    if abs(phi) <= 1.5707963267948966:
        result = _div(kp * sinp * cosp, delta * 1.5707963267948966)
        result *= ellint_rf_imp(0.0, kp, 1.0) + _div(k2 * ellint_rj(0.0, kp, 1.0, _div(kp * c2, delta2)), 3.0 * delta2)
    else:
        rkp = _sqrt(kp)
        ratio = 0.0
        if rkp == 1.0:
            return _raise_domain_error(function, 'When 1-k^2 == 1 then phi must be < Pi/2, but got phi = %1%', phi)
        ratio = _div(ellint_f_imp(phi, rkp, k2), ellint_k_imp(rkp, k2))
        result = ratio + (ellint_k_imp_3(k) * jacobi_zeta_imp(phi, rkp, k2))/1.5707963267948966
    return result
def heuman_lambda(k, phi):
    return checked_narrowing_cast(heuman_lambda_imp(phi, k), 'boost::math::heuman_lambda<%1%>(%1%,%1%)')
def heuman_lambda_2(k, phi):
    return heuman_lambda(k, phi)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_1 import ellint_f_imp, ellint_k_imp, ellint_k_imp_3
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.ellint_rj import ellint_rj
from ..special_functions.jacobi_zeta import jacobi_zeta_imp
