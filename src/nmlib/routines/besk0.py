from .._rt import exp, log, sqrt
from .besi0 import besi0
from .besk0e import besk0e
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTK0_ = [0]
XSML_ = [0.0]
XMAX_ = [0.0]
BK0CS = [-0.03532739323390277, 0.3442898999246285, 0.0359799365153615, 0.001264615411446926, 
    2.286212103119451e-05, 2.5347910790261e-07, 1.90451637722e-09, 1.034969525e-11, 4.259816e-14, 
    1.3744e-16, 3.5e-19]

def besk0(_X):
    """Compute the modified (hyperbolic) Bessel function of the third kind of order zero."""
    BESK0 = 0.0
    X = _X[0][_X[1]]
    XMAXT = Y = 0.0
    if FIRST_[0]:
        NTK0_[0] = inits((BK0CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
        XMAXT = -log(r1mach(([1], 0)))
        XMAX_[0] = XMAXT - 0.5*XMAXT*log(XMAXT)/(XMAXT + 0.5) - 0.01
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESK0'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        BESK0 = 0.0
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESK0'], 0), (['X SO BIG K0 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        if X > XMAX_[0]:
            return BESK0
        BESK0 = exp(-X)*besk0e(_X)
        return BESK0
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESK0 = -(log(0.5*X)*besi0(_X)) - 0.25 + csevl(([0.5*Y - 1.0], 0), (BK0CS, 0), (NTK0_, 0))
    return BESK0
