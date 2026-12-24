"""Translated from rng/default.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fprintf, _fputc, _getenv, _imod, _strcmp

def gsl_rng_env_setup():
    seed = 0
    p = _getenv('GSL_RNG_TYPE')
    if p is not None:
        t0 = gsl_rng_types_setup()
        _mt.gsl_rng_default = None
        t = t0
        while t[0][t[1]] is not None:
            if _strcmp(p, t[0][t[1]].name) == 0:
                _mt.gsl_rng_default = t[0][t[1]]
                break
            t = (t[0], t[1] + 1)
        if _mt.gsl_rng_default is None:
            i = 0
            _fprintf('stderr', 'GSL_RNG_TYPE=%s not recognized\n', p)
            _fprintf('stderr', 'Valid generator types are:\n')
            t = t0
            while t[0][t[1]] is not None:
                _fprintf('stderr', ' %18s', t[0][t[1]].name)
                if _imod((i := (i + 1)), 4) == 0:
                    _fputc(10, 'stderr')
                t = (t[0], t[1] + 1)
            _fputc(10, 'stderr')
            gsl_error('unknown generator', 4)
            return None
        _fprintf('stderr', 'GSL_RNG_TYPE=%s\n', _mt.gsl_rng_default.name)
    else:
        _mt.gsl_rng_default = gsl_rng_mt19937
    p = _getenv('GSL_RNG_SEED')
    if p is not None:
        seed = strtoul(p, None, 0)
        _fprintf('stderr', 'GSL_RNG_SEED=%lu\n', seed)
    _mt.gsl_rng_default_seed = seed
    return _mt.gsl_rng_default
from .._err import gsl_error
from ..rng.mt import gsl_rng_mt19937
from ..rng.types import gsl_rng_types_setup
from ..rng import mt as _mt
