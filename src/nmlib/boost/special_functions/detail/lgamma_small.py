"""lgamma_small

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/detail/lgamma_small.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

P_169 = [-0.01803556856784494, 0.02512664961998968, 0.049410315156753225, 0.0172491608709614, -0.0002594535632054381, -0.0005410098692152044, -3.245886498259485e-05]
Q_162 = [1.0, 1.962029871977952, 1.4801966942423133, 0.5413914320717209, 0.09885042511280101, 0.008213096746488934, 0.00022493629192211576, -2.2335276320861708e-07]
P_170 = [0.04906224540690395, -0.09691175301595212, -0.4149833583594954, -0.4065671242119384, -0.1584135863906922, -0.024014982064857155, -0.0010034668769627955]
Q_163 = [1.0, 3.0234982984646304, 3.4873958536072385, 1.9141558827442668, 0.5071377386143635, 0.05770397226904519, 0.001957681026011072]
P_171 = [-0.029232972183027003, 0.14421626775719232, -0.14244039073863127, 0.05428096940550536, -0.008505359768683364, 0.0004311713426792973]
Q_164 = [1.0, -1.5016935605448505, 0.846973248876495, -0.22009515181499575, 0.02558279715597587, -0.0010066679553914337, -8.271935218912905e-07]
def lgamma_small_imp(z, zm1, zm2):
    result = 0.0
    if not (zm1 == 0.0 or zm2 == 0.0):
        if z > 2.0:
            if z >= 3.0:
                while True:
                    z -= 1.0
                    zm2 -= 1.0
                    result += _log(z)
                    if not z >= 3.0: break
                zm2 = z - 2.0
            Y = 0.15896368026733398
            r = zm2 * (z + 1.0)
            R = evaluate_polynomial_5(P_169, zm2)
            R = _div(R, evaluate_polynomial_6(Q_162, zm2))
            result += r * 0.15896368026733398 + r * R
        else:
            if z < 1.0:
                result += -_log(z)
                zm2 = zm1
                zm1 = z
                z += 1.0
            if z <= 1.5:
                Y2 = 0.5281534194946289
                r2 = _div(evaluate_polynomial_5(P_170, zm1), evaluate_polynomial_5(Q_163, zm1))
                prefix = zm1 * zm2
                result += prefix * 0.5281534194946289 + prefix * r2
            else:
                Y3 = 0.45201730728149414
                r3 = zm2 * zm1
                R2 = _div(evaluate_polynomial_4(P_171, -zm2), evaluate_polynomial_5(Q_164, -zm2))
                result += r3 * 0.45201730728149414 + r3 * R2
    return result

# names of other modules; imported last because the modules refer to each other
from ...tools.rational import evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6
