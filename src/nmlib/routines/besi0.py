from .._rt import exp, log, sqrt
from .besi0e import besi0e
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTI0_ = [0]
XSML_ = [0.0]
XMAX_ = [0.0]
BI0CS = [-0.07660547252839145, 1.9273379539938083, 0.22826445869203013, 0.013048914667072904, 
    0.0004344270900816487, 9.42265768600193e-06, 1.4340062895106e-07, 1.61384906966e-09, 1.396650044e-11, 
    9.579451e-14, 5.3339e-16, 2.45e-18]

def besi0(_X):
    """Compute the hyperbolic Bessel function of the first kind of order zero."""
    BESI0 = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTI0_[0] = inits((BI0CS, 0), ([12], 0), ([0.1*r1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.5*r1mach(([3], 0)))
        XMAX_[0] = log(r1mach(([2], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 3.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESI0'], 0), (['ABS(X) SO BIG I0 OVERFLOWS'], 0), ([1], 0), ([2], 0))
        BESI0 = exp(Y)*besi0e(_X)
        return BESI0
    BESI0 = 1.0
    if Y > XSML_[0]:
        BESI0 = 2.75 + csevl(([Y*Y/4.5 - 1.0], 0), (BI0CS, 0), (NTI0_, 0))
    return BESI0
