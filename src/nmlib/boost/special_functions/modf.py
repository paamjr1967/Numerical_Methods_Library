"""modf

Copyright John Maddock 2007.
Copyright Matt Borland 2024.

Translated from boost/math/special_functions/modf.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def modf(v, ipart):
    ipart[0][ipart[1]] = ltrunc(v)
    return v - float(ipart[0][ipart[1]])
def modf_2(v, ipart):
    return modf(v, ipart)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.trunc import ltrunc
