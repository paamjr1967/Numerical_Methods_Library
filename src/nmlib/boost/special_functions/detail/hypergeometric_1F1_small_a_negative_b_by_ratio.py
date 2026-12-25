"""hypergeometric_1F1_small_a_negative_b_by_ratio

Copyright 2018 John Maddock

Translated from boost/math/special_functions/detail/hypergeometric_1F1_small_a_negative_b_by_ratio.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def max_b_for_1F1_small_a_negative_b_by_ratio(z):
    if z < -998.0:
        return (z * 2.0)/3.0
    max_b = [[0.0, -47.30459976196289], [-6.727499961853027, -52.035099029541016], [-8.954299926757812, -57.23860168457031], [-11.91819953918457, -62.962501525878906], [-14.420999526977539, -69.25869750976562], [-19.194299697875977, -76.18460083007812], [-23.225200653076172, -83.8030014038086], [-28.102399826049805, -92.18329620361328], [-34.00389862060547, -101.4020004272461], [-37.404300689697266, -111.54199981689453], [-45.259300231933594, -122.69599914550781], [-54.76369857788086, -134.96600341796875], [-60.2401008605957, -148.46200561523438], [-72.8905029296875, -163.30799865722656], [-88.19750213623047, -179.63900756835938], [-88.19750213623047, -197.60299682617188], [-106.71900177001953, -217.36300659179688], [-129.1300048828125, -239.10000610351562], [-142.04299926757812, -263.010009765625], [-156.2469940185547, -289.3110046386719], [-189.0590057373047, -318.24200439453125], [-207.96499633789062, -350.0660095214844], [-228.76199340820312, -385.072998046875], [-276.8009948730469, -423.5799865722656], [-304.48199462890625, -465.93798828125], [-334.92999267578125, -512.531982421875], [-368.4230041503906, -563.7849731445312], [-405.2650146484375, -620.1630249023438], [-445.7919921875, -682.1799926757812], [-539.4080200195312, -750.3980102539062], [-593.3489990234375, -825.43701171875], [-652.6829833984375, -907.9810180664062], [-717.9520263671875, -998.7789916992188]]
    p = _lower_bound((max_b, 0), _padd((max_b, 0), 33), z, (lambda a, value: a[1] > value))
    b = (_t1 := (p := (p[0], p[1] - 1)))[0][_t1[1]][0] if (p[1] - (max_b, 0)[1]) != 0 else 0.0
    b += 0.0
    return b
def hypergeometric_1F1_small_a_negative_b_by_ratio(a, b, z, log_scaling):
    iterations = itrunc(-b)
    max_iter = [1000000]
    ratio = function_ratio_from_forwards_recurrence(hypergeometric_1F1_recurrence_b_coefficients().init(a, b, z), 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_1F1_small_a_negative_b_by_ratio<%1%>(%1%,%1%,%1%)', max_iter[0])
    first = 1.0
    second = _div(1.0, ratio)
    scaling1 = [0]
    second = apply_recurrence_relation_forward(hypergeometric_1F1_recurrence_b_coefficients().init(a, b + 1.0, z), iterations & 0xffffffff, first, second, (scaling1, 0), None)
    scaling2 = [0]
    first = hypergeometric_1F1_imp(a, b + float(iterations) + 1.0, z, (scaling2, 0))
    log_scaling[0][log_scaling[1]] += scaling2[0] - scaling1[0]
    return _div(first, second)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.hypergeometric_1F1_recurrence import hypergeometric_1F1_recurrence_b_coefficients
from ...special_functions.hypergeometric_1F1 import hypergeometric_1F1_imp
from ...special_functions.trunc import itrunc
from ...tools.recurrence import apply_recurrence_relation_forward, function_ratio_from_forwards_recurrence
