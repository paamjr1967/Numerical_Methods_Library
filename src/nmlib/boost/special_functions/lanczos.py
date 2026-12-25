"""lanczos

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/lanczos.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

num = [56906521.913471565, 103794043.11634454, 86363131.2881386, 43338889.32467614, 14605578.087685067, 3481712.154980646, 601859.6171681099, 75999.29304014542, 6955.999602515376, 449.9445569063168, 19.519927882476175, 0.5098416655656676, 0.006061842346248907]
denom = [0, 39916800, 120543840, 150917976, 105258076, 45995730, 13339535, 2637558, 357423, 32670, 1925, 66, 1]
num_2 = [23531376880.41076, 42919803642.6491, 35711959237.35567, 17921034426.03721, 6039542586.352028, 1439720407.3117216, 248874557.86205417, 31426415.585400194, 2876370.6289353725, 186056.26539522348, 8071.672002365816, 210.82427775157936, 2.5066282746310002]
def lanczos13m53_lanczos_sum(z):
    return evaluate_rational_6(num_2, denom, z)
def lanczos13m53_lanczos_sum_expG_scaled(z):
    return evaluate_rational_6(num, denom, z)
def lanczos13m53_g():
    return 6.02468004077673

# names of other modules; imported last because the modules refer to each other
from ..tools.rational import evaluate_rational_6
