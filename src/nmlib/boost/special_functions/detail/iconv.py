"""iconv

Copyright (c) 2009 John Maddock

Translated from boost/math/special_functions/detail/iconv.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def iconv_imp(v):
    return _i32(v)
def iconv(v):
    return iconv_imp(v)
