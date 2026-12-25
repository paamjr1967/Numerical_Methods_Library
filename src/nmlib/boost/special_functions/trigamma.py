"""trigamma

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/trigamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

P_1_2 = [-1.1093280605946045, -3.831067447261932, -3.3703848401898284, 0.2808057446798121, 1.6638069578676165, 0.6446838681910284]
Q_1_2 = [1.0, 3.453538966854115, 4.520892698785143, 2.701273417835153, 0.6446879839978561, -2.0314516859987727e-07]
P_2_4 = [-1.3803835004508848e-08, 0.5000004915854026, 1.6077979838469347, 2.5645435828098253, 2.0534873203680393, 0.7456698111156592]
Q_2_4 = [1.0, 2.882278766237617, 4.168166055409092, 2.7853527819234465, 0.7496767184804479, -0.0005706911241624681]
P_4_inf = [6.894758194870125e-18, 0.49999999999998973, 1.0177274392923794, 2.498208511343429, 2.1921221359427596, 1.5897035272532765, 0.40154388356961734]
Q_4_inf = [1.0, 1.7021215452463931, 4.4290431747556465, 2.9745631894384923, 2.3013614809773615, 0.28360399799075753, 0.022892987908906898]
def trigamma_prec(x):
    if x <= 2.0:
        return _div(2.109325408935547 + _div(evaluate_polynomial_4(P_1_2, x), evaluate_polynomial_4(Q_1_2, x)), x * x)
    elif x <= 4.0:
        y = _div(1.0, x)
        return _div(1.0 + _div(evaluate_polynomial_4(P_2_4, y), evaluate_polynomial_4(Q_2_4, y)), x)
    y2 = _div(1.0, x)
    return _div(1.0 + _div(evaluate_polynomial_5(P_4_inf, y2), evaluate_polynomial_5(Q_4_inf, y2)), x)
def trigamma_dispatch(x):
    result = 0.0
    if x <= 0.0:
        z = 1.0 - x
        if _floor(x) == x:
            return _raise_pole_error('boost::math::trigamma<%1%>(%1%)', None, 1.0 - x)
        s = sin_pi(x) if abs(x) < abs(z) else sin_pi(z)
        return result - trigamma_prec(z) + _div(9.869604401089358, s * s)
    if x < 1.0:
        result = _div(1.0, x * x)
        x += 1.0
    return result + trigamma_prec(x)
def trigamma(x):
    return checked_narrowing_cast(trigamma_dispatch(x), 'boost::math::trigamma<%1%>(%1%)')
def trigamma_2(x):
    return trigamma(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.sin_pi import sin_pi
from ..tools.rational import evaluate_polynomial_4, evaluate_polynomial_5
