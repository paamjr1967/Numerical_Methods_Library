"""jacobi_zeta

Copyright (c) 2015 John Maddock

Translated from boost/math/special_functions/jacobi_zeta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

def jacobi_zeta_imp(phi, k, kp):
    invert = False
    if phi < 0.0:
        phi = abs(phi)
        invert = True
    result = 0.0
    sinp = _sin(phi)
    cosp = _cos(phi)
    c2 = cosp * cosp
    one_minus_ks2 = kp + c2 - kp * c2
    k2 = k * k
    if k == 1.0:
        result = sinp * float(_sign(cosp))
    else:
        result = _div(k2 * sinp * cosp * _sqrt(one_minus_ks2) * ellint_rj_imp(0.0, kp, 1.0, one_minus_ks2), 3.0 * ellint_k_imp(k, kp))
    return -result if invert else result
def jacobi_zeta_imp_2(phi, k):
    return jacobi_zeta_imp(phi, k, 1.0 - k * k)
def jacobi_zeta(k, phi):
    return checked_narrowing_cast(jacobi_zeta_imp_2(phi, k), 'boost::math::jacobi_zeta<%1%>(%1%,%1%)')
def jacobi_zeta_2(k, phi):
    return jacobi_zeta(k, phi)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_1 import ellint_k_imp
from ..special_functions.ellint_rj import ellint_rj_imp
