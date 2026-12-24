"""Translated from rng/random.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _Struct, _i64, _ps
from .._types import gsl_rng_type

class random8_state_t(_Struct):
    __slots__ = ('x',)

    def __init__(self, x=0):
        self.x = x

    def copy(self):
        return random8_state_t(self.x)

class random32_state_t(_Struct):
    __slots__ = ('i', 'j', 'x')

    def __init__(self, i=0, j=0, x=None):
        self.i = i
        self.j = j
        self.x = [0] * 7 if x is None else x

    def copy(self):
        return random32_state_t(self.i, self.j, list(self.x))

class random64_state_t(_Struct):
    __slots__ = ('i', 'j', 'x')

    def __init__(self, i=0, j=0, x=None):
        self.i = i
        self.j = j
        self.x = [0] * 15 if x is None else x

    def copy(self):
        return random64_state_t(self.i, self.j, list(self.x))

class random128_state_t(_Struct):
    __slots__ = ('i', 'j', 'x')

    def __init__(self, i=0, j=0, x=None):
        self.i = i
        self.j = j
        self.x = [0] * 31 if x is None else x

    def copy(self):
        return random128_state_t(self.i, self.j, list(self.x))

class random256_state_t(_Struct):
    __slots__ = ('i', 'j', 'x')

    def __init__(self, i=0, j=0, x=None):
        self.i = i
        self.j = j
        self.x = [0] * 63 if x is None else x

    def copy(self):
        return random256_state_t(self.i, self.j, list(self.x))

def random8_get(vstate):
    state = _ps(vstate, random8_state_t)
    state.x = 1103515245 * state.x + 12345 & 18446744073709551615 & 2147483647
    return state.x

def random_get(i, j, n, x):
    x_b, x_o = x or _N
    x_b[x_o + i[0][i[1]]] = x_b[x_o + i[0][i[1]]] + x_b[x_o + j[0][j[1]]] & 18446744073709551615
    k = _i64(x_b[x_o + i[0][i[1]]] >> 1 & 2147483647)
    i[0][i[1]] += 1
    if i[0][i[1]] == n:
        i[0][i[1]] = 0
    j[0][j[1]] += 1
    if j[0][j[1]] == n:
        j[0][j[1]] = 0
    return k

def random32_get(vstate):
    state = _ps(vstate, random32_state_t)
    k = random_get((_Field(state, 'i'), 0), (_Field(state, 'j'), 0), 7, (state.x, 0)) & 18446744073709551615
    return k

def random64_get(vstate):
    state = _ps(vstate, random64_state_t)
    k = random_get((_Field(state, 'i'), 0), (_Field(state, 'j'), 0), 15, (state.x, 0))
    return k & 18446744073709551615

def random128_get(vstate):
    state = _ps(vstate, random128_state_t)
    k = random_get((_Field(state, 'i'), 0), (_Field(state, 'j'), 0), 31, (state.x, 0)) & 18446744073709551615
    return k

def random256_get(vstate):
    state = _ps(vstate, random256_state_t)
    k = random_get((_Field(state, 'i'), 0), (_Field(state, 'j'), 0), 63, (state.x, 0))
    return k & 18446744073709551615

def random8_get_double(vstate):
    return random8_get(vstate) / 2147483648.0

def random32_get_double(vstate):
    return random32_get(vstate) / 2147483648.0

def random64_get_double(vstate):
    return random64_get(vstate) / 2147483648.0

def random128_get_double(vstate):
    return random128_get(vstate) / 2147483648.0

def random256_get_double(vstate):
    return random256_get(vstate) / 2147483648.0

def random8_bsd_set(vstate, s):
    state = _ps(vstate, random8_state_t)
    if s == 0:
        s = 1
    state.x = s

def random32_bsd_set(vstate, s):
    state = _ps(vstate, random32_state_t)
    bsd_initialize((state.x, 0), 7, s)
    state.i = 3
    state.j = 0
    for i in range(70):
        random32_get(state)

def random64_bsd_set(vstate, s):
    state = _ps(vstate, random64_state_t)
    bsd_initialize((state.x, 0), 15, s)
    state.i = 1
    state.j = 0
    for i in range(150):
        random64_get(state)

def random128_bsd_set(vstate, s):
    state = _ps(vstate, random128_state_t)
    bsd_initialize((state.x, 0), 31, s)
    state.i = 3
    state.j = 0
    for i in range(310):
        random128_get(state)

def random256_bsd_set(vstate, s):
    state = _ps(vstate, random256_state_t)
    bsd_initialize((state.x, 0), 63, s)
    state.i = 1
    state.j = 0
    for i in range(630):
        random256_get(state)

def bsd_initialize(x, n, s):
    x_b, x_o = x or _N
    if s == 0:
        s = 1
    x_b[x_o] = s
    for i in range(1, n):
        x_b[x_o + i] = 1103515245 * x_b[x_o + (i - 1)] + 12345 & 18446744073709551615

def libc5_initialize(x, n, s):
    x_b, x_o = x or _N
    if s == 0:
        s = 1
    x_b[x_o] = s
    for i in range(1, n):
        x_b[x_o + i] = 1103515145 * x_b[x_o + (i - 1)] + 12345 & 18446744073709551615

def glibc2_initialize(x, n, s):
    x_b, x_o = x or _N
    if s == 0:
        s = 1
    x_b[x_o] = s
    for i in range(1, n):
        h = _i64(s // 127773)
        t = _i64(16807 * (s - h * 127773) - h * 2836)
        if t < 0:
            s = t + 2147483647 & 18446744073709551615
        else:
            s = t & 18446744073709551615
        x_b[x_o + i] = s

def random8_glibc2_set(vstate, s):
    state = _ps(vstate, random8_state_t)
    if s == 0:
        s = 1
    state.x = s

def random32_glibc2_set(vstate, s):
    state = _ps(vstate, random32_state_t)
    glibc2_initialize((state.x, 0), 7, s)
    state.i = 3
    state.j = 0
    for i in range(70):
        random32_get(state)

def random64_glibc2_set(vstate, s):
    state = _ps(vstate, random64_state_t)
    glibc2_initialize((state.x, 0), 15, s)
    state.i = 1
    state.j = 0
    for i in range(150):
        random64_get(state)

def random128_glibc2_set(vstate, s):
    state = _ps(vstate, random128_state_t)
    glibc2_initialize((state.x, 0), 31, s)
    state.i = 3
    state.j = 0
    for i in range(310):
        random128_get(state)

def random256_glibc2_set(vstate, s):
    state = _ps(vstate, random256_state_t)
    glibc2_initialize((state.x, 0), 63, s)
    state.i = 1
    state.j = 0
    for i in range(630):
        random256_get(state)

def random8_libc5_set(vstate, s):
    state = _ps(vstate, random8_state_t)
    if s == 0:
        s = 1
    state.x = s

def random32_libc5_set(vstate, s):
    state = _ps(vstate, random32_state_t)
    libc5_initialize((state.x, 0), 7, s)
    state.i = 3
    state.j = 0
    for i in range(70):
        random32_get(state)

def random64_libc5_set(vstate, s):
    state = _ps(vstate, random64_state_t)
    libc5_initialize((state.x, 0), 15, s)
    state.i = 1
    state.j = 0
    for i in range(150):
        random64_get(state)

def random128_libc5_set(vstate, s):
    state = _ps(vstate, random128_state_t)
    libc5_initialize((state.x, 0), 31, s)
    state.i = 3
    state.j = 0
    for i in range(310):
        random128_get(state)

def random256_libc5_set(vstate, s):
    state = _ps(vstate, random256_state_t)
    libc5_initialize((state.x, 0), 63, s)
    state.i = 1
    state.j = 0
    for i in range(630):
        random256_get(state)
random_glibc2_type = gsl_rng_type('random-glibc2', 2147483647, 0, 256, random128_glibc2_set, random128_get, random128_get_double)
random8_glibc2_type = gsl_rng_type('random8-glibc2', 2147483647, 0, 8, random8_glibc2_set, random8_get, random8_get_double)
random32_glibc2_type = gsl_rng_type('random32-glibc2', 2147483647, 0, 64, random32_glibc2_set, random32_get, random32_get_double)
random64_glibc2_type = gsl_rng_type('random64-glibc2', 2147483647, 0, 128, random64_glibc2_set, random64_get, random64_get_double)
random128_glibc2_type = gsl_rng_type('random128-glibc2', 2147483647, 0, 256, random128_glibc2_set, random128_get, random128_get_double)
random256_glibc2_type = gsl_rng_type('random256-glibc2', 2147483647, 0, 512, random256_glibc2_set, random256_get, random256_get_double)
random_libc5_type = gsl_rng_type('random-libc5', 2147483647, 0, 256, random128_libc5_set, random128_get, random128_get_double)
random8_libc5_type = gsl_rng_type('random8-libc5', 2147483647, 0, 8, random8_libc5_set, random8_get, random8_get_double)
random32_libc5_type = gsl_rng_type('random32-libc5', 2147483647, 0, 64, random32_libc5_set, random32_get, random32_get_double)
random64_libc5_type = gsl_rng_type('random64-libc5', 2147483647, 0, 128, random64_libc5_set, random64_get, random64_get_double)
random128_libc5_type = gsl_rng_type('random128-libc5', 2147483647, 0, 256, random128_libc5_set, random128_get, random128_get_double)
random256_libc5_type = gsl_rng_type('random256-libc5', 2147483647, 0, 512, random256_libc5_set, random256_get, random256_get_double)
random_bsd_type = gsl_rng_type('random-bsd', 2147483647, 0, 256, random128_bsd_set, random128_get, random128_get_double)
random8_bsd_type = gsl_rng_type('random8-bsd', 2147483647, 0, 8, random8_bsd_set, random8_get, random8_get_double)
random32_bsd_type = gsl_rng_type('random32-bsd', 2147483647, 0, 64, random32_bsd_set, random32_get, random32_get_double)
random64_bsd_type = gsl_rng_type('random64-bsd', 2147483647, 0, 128, random64_bsd_set, random64_get, random64_get_double)
random128_bsd_type = gsl_rng_type('random128-bsd', 2147483647, 0, 256, random128_bsd_set, random128_get, random128_get_double)
random256_bsd_type = gsl_rng_type('random256-bsd', 2147483647, 0, 512, random256_bsd_set, random256_get, random256_get_double)
gsl_rng_random_libc5 = random_libc5_type
gsl_rng_random8_libc5 = random8_libc5_type
gsl_rng_random32_libc5 = random32_libc5_type
gsl_rng_random64_libc5 = random64_libc5_type
gsl_rng_random128_libc5 = random128_libc5_type
gsl_rng_random256_libc5 = random256_libc5_type
gsl_rng_random_glibc2 = random_glibc2_type
gsl_rng_random8_glibc2 = random8_glibc2_type
gsl_rng_random32_glibc2 = random32_glibc2_type
gsl_rng_random64_glibc2 = random64_glibc2_type
gsl_rng_random128_glibc2 = random128_glibc2_type
gsl_rng_random256_glibc2 = random256_glibc2_type
gsl_rng_random_bsd = random_bsd_type
gsl_rng_random8_bsd = random8_bsd_type
gsl_rng_random32_bsd = random32_bsd_type
gsl_rng_random64_bsd = random64_bsd_type
gsl_rng_random128_bsd = random128_bsd_type
gsl_rng_random256_bsd = random256_bsd_type
