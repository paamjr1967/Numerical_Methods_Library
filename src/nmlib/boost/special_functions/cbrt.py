"""cbrt

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/cbrt.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf

P_151 = [0.37568269008611815, 1.3304968705558025, -1.4897101632445036, 1.2875573098219835, -0.6398703759826468, 0.13584489959258636]
correction = [0.6299605249474366, 0.7937005259840998, 1.0, 1.2599210498948732, 1.5874010519681996]
def cbrt_imp(z):
    if _isinf(z) or z == 0.0:
        return z
    if not _isfinite(z):
        return _raise_domain_error('boost::math::cbrt<%1%>(%1%)', 'Argument to function must be finite but got %1%.', z)
    i_exp = [0]
    sign = 1
    if z < 0.0:
        z = -z
        sign = -sign
    guess = _frexp(z, (i_exp, 0))
    original_i_exp = i_exp[0]
    guess = evaluate_polynomial_4(P_151, guess)
    i_exp3 = _idiv(i_exp[0], 3)
    if abs(i_exp3) < 64:
        if i_exp3 > 0:
            guess *= float((1 << i_exp3) & 0xffffffffffffffff)
        else:
            guess = _div(guess, float((1 << -i_exp3) & 0xffffffffffffffff))
    else:
        guess = _ldexp(guess, i_exp3)
    i_exp[0] = _imod(i_exp[0], 3)
    guess *= correction[i_exp[0] + 2]
    prec3 = 17
    new_prec = 20
    eps = 1.9073486328125e-06
    diff = 0.0
    if original_i_exp < 1021:
        while True:
            g3 = guess * guess * guess
            diff = _div(g3 + z + z, g3 + g3 + z)
            guess *= diff
            if not abs(1.0 - diff) > eps: break
    else:
        while True:
            g2 = guess * guess
            diff = _div(g2 - _div(z, guess), 2.0 * guess + _div(z, g2))
            guess -= diff
            if not guess * eps < abs(diff): break
    return float(sign) * guess
def cbrt(z):
    return cbrt_imp(z)
def cbrt_2(z):
    return cbrt(z)

# names of other modules; imported last because the modules refer to each other
from ..tools.rational import evaluate_polynomial_4
