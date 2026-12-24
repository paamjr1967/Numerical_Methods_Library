"""Translated from rng/types.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _abort
gsl_rng_generator_types = [None] * 100

def gsl_rng_types_setup():
    i = 0
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_borosh13
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_cmrg
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_coveyou
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_fishman18
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_fishman20
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_fishman2x
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_gfsr4
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_knuthran
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_knuthran2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_knuthran2002
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_lecuyer21
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_minstd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_mrg
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_mt19937
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_mt19937_1999
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_mt19937_1998
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_r250
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ran0
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ran1
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ran2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ran3
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_rand
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_rand48
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random128_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random128_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random128_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random256_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random256_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random256_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random32_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random32_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random32_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random64_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random64_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random64_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random8_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random8_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random8_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random_bsd
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random_glibc2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_random_libc5
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_randu
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranf
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlux
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlux389
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlxd1
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlxd2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlxs0
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlxs1
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranlxs2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_ranmar
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_slatec
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_taus
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_taus2
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_taus113
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_transputer
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_tt800
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_uni
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_uni32
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_vax
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_waterman14
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = gsl_rng_zuf
    i += 1
    if i == 100:
        _abort()
    gsl_rng_generator_types[i] = None
    i += 1
    return (gsl_rng_generator_types, 0)
from ..rng.borosh13 import gsl_rng_borosh13
from ..rng.cmrg import gsl_rng_cmrg
from ..rng.coveyou import gsl_rng_coveyou
from ..rng.fishman18 import gsl_rng_fishman18
from ..rng.fishman20 import gsl_rng_fishman20
from ..rng.fishman2x import gsl_rng_fishman2x
from ..rng.gfsr4 import gsl_rng_gfsr4
from ..rng.knuthran import gsl_rng_knuthran
from ..rng.knuthran2 import gsl_rng_knuthran2
from ..rng.knuthran2002 import gsl_rng_knuthran2002
from ..rng.lecuyer21 import gsl_rng_lecuyer21
from ..rng.minstd import gsl_rng_minstd
from ..rng.mrg import gsl_rng_mrg
from ..rng.mt import gsl_rng_mt19937, gsl_rng_mt19937_1998, gsl_rng_mt19937_1999
from ..rng.r250 import gsl_rng_r250
from ..rng.ran0 import gsl_rng_ran0
from ..rng.ran1 import gsl_rng_ran1
from ..rng.ran2 import gsl_rng_ran2
from ..rng.ran3 import gsl_rng_ran3
from ..rng.rand import gsl_rng_rand
from ..rng.rand48 import gsl_rng_rand48
from ..rng.random import gsl_rng_random128_bsd, gsl_rng_random128_glibc2, gsl_rng_random128_libc5, gsl_rng_random256_bsd, gsl_rng_random256_glibc2, gsl_rng_random256_libc5, gsl_rng_random32_bsd, gsl_rng_random32_glibc2, gsl_rng_random32_libc5, gsl_rng_random64_bsd, gsl_rng_random64_glibc2, gsl_rng_random64_libc5, gsl_rng_random8_bsd, gsl_rng_random8_glibc2, gsl_rng_random8_libc5, gsl_rng_random_bsd, gsl_rng_random_glibc2, gsl_rng_random_libc5
from ..rng.randu import gsl_rng_randu
from ..rng.ranf import gsl_rng_ranf
from ..rng.ranlux import gsl_rng_ranlux, gsl_rng_ranlux389
from ..rng.ranlxd import gsl_rng_ranlxd1, gsl_rng_ranlxd2
from ..rng.ranlxs import gsl_rng_ranlxs0, gsl_rng_ranlxs1, gsl_rng_ranlxs2
from ..rng.ranmar import gsl_rng_ranmar
from ..rng.slatec import gsl_rng_slatec
from ..rng.taus import gsl_rng_taus, gsl_rng_taus2
from ..rng.taus113 import gsl_rng_taus113
from ..rng.transputer import gsl_rng_transputer
from ..rng.tt import gsl_rng_tt800
from ..rng.uni import gsl_rng_uni
from ..rng.uni32 import gsl_rng_uni32
from ..rng.vax import gsl_rng_vax
from ..rng.waterman14 import gsl_rng_waterman14
from ..rng.zuf import gsl_rng_zuf
