"""airy_ai_bi_zero

Copyright (c) 2013 Christopher Kormanyos

Translated from boost/math/special_functions/detail/airy_ai_bi_zero.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def equation_as_10_4_105(z):
    one_over_z = _div(1.0, z)
    one_over_z_squared = one_over_z * one_over_z
    z_pow_third = cbrt(z)
    z_pow_two_thirds = z_pow_third * z_pow_third
    fz = z_pow_two_thirds * (((((485.5290969259571 * one_over_z_squared - 15.509155201673648) * one_over_z_squared + 0.9298442322530864) * one_over_z_squared - 0.1388888888888889) * one_over_z_squared + 0.10416666666666667) * one_over_z_squared + 1.0)
    return fz
def initial_guess(m):
    guess = 0.0
    if m == 0:
        guess = 0.0
    elif m == 1:
        guess = -2.338107410459767
    elif m == 2:
        guess = -4.08794944413097
    elif m == 3:
        guess = -5.520559828095551
    elif m == 4:
        guess = -6.786708090071759
    elif m == 5:
        guess = -7.944133587120853
    elif m == 6:
        guess = -9.02265085334098
    elif m == 7:
        guess = -10.040174341558085
    elif m == 8:
        guess = -11.008524303733262
    elif m == 9:
        guess = -11.936015563236262
    elif m == 10:
        guess = -12.828776752865757
    else:
        t = (9.42477796076938 * (float(m) * 4.0 - 1.0))/8.0
        guess = -equation_as_10_4_105(t)
    return guess
class function_object_ai_and_ai_prime():
    _shared = ('my_pol',)
    def __init__(self):
        pass
    def __call__(self, x):
        return [airy_ai_imp(x), airy_ai_prime_imp(x)]
def initial_guess_2(m):
    guess = 0.0
    if m == 0:
        guess = 0.0
    elif m == 1:
        guess = -1.173713222709128
    elif m == 2:
        guess = -3.271093302836353
    elif m == 3:
        guess = -4.830737841662016
    elif m == 4:
        guess = -6.169852128310251
    elif m == 5:
        guess = -7.376762079367763
    elif m == 6:
        guess = -8.491948846509388
    elif m == 7:
        guess = -9.538194379346239
    elif m == 8:
        guess = -10.529913506705357
    elif m == 9:
        guess = -11.476953551278779
    elif m == 10:
        guess = -12.386417138582738
    else:
        t = (9.42477796076938 * (float(m) * 4.0 - 3.0))/8.0
        guess = -equation_as_10_4_105(t)
    return guess
class function_object_bi_and_bi_prime():
    _shared = ('my_pol',)
    def __init__(self):
        pass
    def __call__(self, x):
        return [airy_bi_imp(x), airy_bi_prime_imp(x)]

# names of other modules; imported last because the modules refer to each other
from ...special_functions.airy import airy_ai_imp, airy_ai_prime_imp, airy_bi_imp, airy_bi_prime_imp
from ...special_functions.cbrt import cbrt
