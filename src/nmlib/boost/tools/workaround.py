"""workaround

Copyright (c) 2006-7 John Maddock

Translated from boost/math/tools/workaround.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def fmod_workaround(a, b):
    return _fmod(a, b)
