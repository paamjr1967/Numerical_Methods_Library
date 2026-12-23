from .._rt import exp, log, sqrt
from .besi1e import besi1e
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTI1_ = [0]
XMIN_ = [0.0]
XSML_ = [0.0]
XMAX_ = [0.0]
BI1CS = [-0.001971713261099859, 0.4073488766754648, 0.03483899429995946, 0.001545394556300123, 
    4.1888521098377e-05, 7.64902676483e-07, 1.0042493924e-08, 9.9322077e-11, 7.6638e-13, 4.741e-15, 2.4e-17]

def besi1(_X):
    """Compute the modified (hyperbolic) Bessel function of the first kind of order one."""
    BESI1 = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTI1_[0] = inits((BI1CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = 2.0*r1mach(([1], 0))
        XSML_[0] = sqrt(4.5*r1mach(([3], 0)))
        XMAX_[0] = log(r1mach(([2], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 3.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESI1'], 0), (['ABS(X) SO BIG I1 OVERFLOWS'], 0), ([2], 0), ([2], 0))
        BESI1 = exp(Y)*besi1e(_X)
        return BESI1
    BESI1 = 0.0
    if Y == 0.0:
        return BESI1
    if Y <= XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESI1'], 0), (['ABS(X) SO SMALL I1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
    if Y > XMIN_[0]:
        BESI1 = 0.5*X
    if Y > XSML_[0]:
        BESI1 = X*(0.875 + csevl(([Y*Y/4.5 - 1.0], 0), (BI1CS, 0), (NTI1_, 0)))
    return BESI1
