"""bessel_j0

Copyright (c) 2006 Xiaogang Zhang

Translated from boost/math/special_functions/detail/bessel_j0.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P1 = [-412986685009.9087, 27282507878.60594, -621407004.2354012, 6630299.79048338, -36629.81465510709, 103.44222815443189, -0.12117036164593528]
Q1 = [2388378799633.229, 26328198300.85965, 139850973.72263435, 456126.9622421994, 936.1402239233771, 1.0, 0.0]
P2 = [-1831.9397969392085, -12254.07816137899, -7287.970246446462, 10341.910641583727, 11725.046279757104, 4417.670702532509, 743.2119668062425, 48.5917033559165]
Q2 = [-357834.78026152303, 245991.0226258631, -84055.06259116957, 18680.99000835919, -2945.876654550934, 333.07310774649073, -25.258076240801554, 1.0]
PC = [22779.090197304686, 41345.38663958076, 21170.523380864943, 3480.648644324927, 153.76201909008356, 0.8896154842421046]
QC = [22779.090197304686, 41370.41249551042, 21215.350561880117, 3502.8735138235606, 157.11159858080893, 1.0]
PS = [-89.22660020080009, -185.91953644342993, -111.83429920482737, -22.300261666214197, -1.244102674583564, -0.008803330304868075]
QS = [5710.502412851206, 11951.131543434614, 7264.278016921102, 1488.7231232283757, 90.59376959499312, 1.0]
def bessel_j0(x):
    value = 0.0
    factor = 0.0
    r = 0.0
    rc = 0.0
    rs = 0.0
    if x == 0.0:
        return 1.0
    if x <= 4.0:
        y = x * x
        r = evaluate_rational_5(P1, Q1, y)
        factor = (x + 2.404825557695773) * (x - 2.40625 - -0.0014244423042272315)
        value = factor * r
    elif x <= 8.0:
        y2 = 1.0 - (x * x)/64.0
        r = evaluate_rational(P2, Q2, y2)
        factor = (x + 5.520078110286311) * (x - 5.51953125 - 0.0005468602863106496)
        value = factor * r
    else:
        y3 = _div(8.0, x)
        y2_2 = y3 * y3
        rc = evaluate_rational_4(PC, QC, y2_2)
        rs = evaluate_rational_4(PS, QS, y2_2)
        factor = _div(0.5641895835477563, _sqrt(x))
        sx = _sin(x)
        cx = _cos(x)
        value = factor * (rc * (cx + sx) - y3 * rs * (sx - cx))
    return value

# names of other modules; imported last because the modules refer to each other
from ...tools.rational import evaluate_rational, evaluate_rational_4, evaluate_rational_5
