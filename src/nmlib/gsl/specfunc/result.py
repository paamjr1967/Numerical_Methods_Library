"""Translated from specfunc/result.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp

def gsl_sf_result_smash_e(re, r):
    if re.e10 == 0:
        r.val = re.val
        r.err = re.err
        return 0
    else:
        av = abs(re.val)
        ae = abs(re.err)
        if ((((1.4916681462400413e-154 < av and av < 1.3407807929942596e+154) and 1.4916681462400413e-154 < ae) and ae < 1.3407807929942596e+154) and -347.1142450808094 < re.e10) and re.e10 < 347.79352931775816:
            scale = _exp(re.e10 * 2.302585092994046)
            r.val = re.val * scale
            r.err = re.err * scale
            return 0
        else:
            return gsl_sf_exp_mult_err_e(re.e10 * 2.302585092994046, 0.0, re.val, re.err, r)
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
