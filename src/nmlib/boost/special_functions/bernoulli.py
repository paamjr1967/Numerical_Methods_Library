"""bernoulli

Copyright 2013 Nikhar Agrawal
Copyright 2013 Christopher Kormanyos
Copyright 2013 John Maddock
Copyright 2013 Paul Bristow

Translated from boost/math/special_functions/bernoulli.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def bernoulli_number_imp(out, start, n):
    i = start
    while i <= 129 and i < start + n:
        out[0][out[1]] = unchecked_bernoulli_imp(i)
        out = (out[0], out[1] + 1)
        i += 1
    for i2 in range(max(130, start), start + n):
        out[0][out[1]] = float(1 if (i2 & 1) != 0 else -1) * _raise_overflow_error('boost::math::bernoulli_b2n<%1%>(n)', None, float(i2))
        out = (out[0], out[1] + 1)
    return out
def bernoulli_b2n(i):
    if i < 0:
        return _raise_domain_error('boost::math::bernoulli_b2n<%1%>', 'Index should be >= 0 but got %1%', float(i))
    result = [0.0]
    bernoulli_number_imp((result, 0), i & 0xffffffffffffffff, 1)
    return result[0]
def bernoulli_b2n_2(i):
    return bernoulli_b2n(i)
def tangent_t2n(i):
    if i < 0:
        return _raise_domain_error('boost::math::tangent_t2n<%1%>', 'Index should be >= 0 but got %1%', float(i))
    result = [0.0]
    get_bernoulli_numbers_cache().copy_tangent_numbers((result, 0), i & 0xffffffffffffffff, 1)
    return result[0]
def tangent_t2n_2(i):
    return tangent_t2n(i)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.detail.bernoulli_details import get_bernoulli_numbers_cache
from ..special_functions.detail.unchecked_bernoulli import unchecked_bernoulli_imp
