"""bessel_i1

Copyright (c) 2017 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/detail/bessel_i1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_155 = [0.08333333333333334, 0.006944444444444342, 0.0003472222222225921, 1.1574074073549872e-05, 2.7557319262547905e-07, 4.920949692800671e-09, 6.834657311305622e-11, 7.593969849687574e-13, 6.9048226527419176e-15, 5.220157095351373e-17, 3.4107204947277713e-19, 1.625212890947171e-21, 1.332898928162291e-23]
P_156 = [0.3989422804014406, -0.14960335516131115, -0.046751042535985374, -0.04090895951581638, -0.05719036414430206, -0.15281895543744928, 3.4582844709771723, -242.6181371595021, 11787.858659934407, -440465.55824434874, 12776777.793414464, -290339039.8236657, 5192386898.222206, -73137844389.67834, 808782448499.486, -6967602516005.787, 46140408096165.83, -229884963945717.25, 832555407333461.8, -2067285045778906.0, 3146401654361325.0, -2213318202179222.0]
P_157 = [0.3989422804014315, -0.1496033551467584, -0.04675105322571776, -0.040904215973769927, -0.05843630344778927]
def bessel_i1_imp(x):
    if x < 7.75:
        a = (x * x)/4.0
        Q = [1.0, 0.5, evaluate_polynomial_11(P_155, a)]
        return (x * evaluate_polynomial_18(Q, a))/2.0
    if x < 500.0:
        return _div(_exp(x) * evaluate_polynomial_28(P_156, _div(1.0, x)), _sqrt(x))
    ex = _exp(x/2.0)
    result = _div(ex * evaluate_polynomial_3(P_157, _div(1.0, x)), _sqrt(x))
    result *= ex
    return result
def bessel_i1(x):
    return bessel_i1_imp(x)

# names of other modules; imported last because the modules refer to each other
from ...tools.rational import evaluate_polynomial_11, evaluate_polynomial_18, evaluate_polynomial_28, evaluate_polynomial_3
