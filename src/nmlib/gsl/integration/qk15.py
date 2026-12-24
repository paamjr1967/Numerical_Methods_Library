"""Translated from integration/qk15.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
xgk = [0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993945, 0.5860872354676911, 0.4058451513773972, 0.20778495500789848, 0.0]
wg = [0.1294849661688697, 0.27970539148927664, 0.3818300505051189, 0.4179591836734694]
wgk = [0.022935322010529224, 0.06309209262997856, 0.10479001032225019, 0.14065325971552592, 0.1690047266392679, 0.19035057806478542, 0.20443294007529889, 0.20948214108472782]

def gsl_integration_qk15(f, a, b, result, abserr, resabs, resasc):
    fv1 = [0.0] * 8
    fv2 = [0.0] * 8
    gsl_integration_qk(8, (xgk, 0), (wg, 0), (wgk, 0), (fv1, 0), (fv2, 0), f, a, b, result, abserr, resabs, resasc)
from ..integration.qk import gsl_integration_qk
