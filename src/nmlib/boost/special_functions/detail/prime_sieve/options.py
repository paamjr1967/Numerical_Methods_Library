"""options

(C) Copyright Matt Borland 2026.

Translated from boost/math/special_functions/detail/prime_sieve/options.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ...._rt import *

class prime_sieve_options():
    def __init__(self):
        self.l1d_bytes = 0
        self.l2_bytes = 0
        self.sieve_bytes = 0
        self.max_threads = 0
        self.chunk_primes = 524288
        self.range_strategy = 0
        self.probable_prime_only = False
