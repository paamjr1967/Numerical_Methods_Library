from .._rt import exp, log, sqrt
from .besi1 import besi1
from .besk1e import besk1e
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTK1_ = [0]
XMIN_ = [0.0]
XSML_ = [0.0]
XMAX_ = [0.0]
BK1CS = [0.02530022733894777, -0.3531559607765449, -0.12261118082265715, -0.006975723859639864, 
    -0.0001730288957513052, -2.4334061415659e-06, -2.21338763073e-08, -1.411488392e-10, -6.666901e-13, 
    -2.4274e-15, -7e-18]

def besk1(_X):
    """Compute the modified (hyperbolic) Bessel function of the third kind of order one."""
    BESK1 = 0.0
    X = _X[0][_X[1]]
    XMAXT = Y = 0.0
    if FIRST_[0]:
        NTK1_[0] = inits((BK1CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = exp(max(log(r1mach(([1], 0))), -log(r1mach(([2], 0)))) + 0.01)
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
        XMAXT = -log(r1mach(([1], 0)))
        XMAX_[0] = XMAXT - 0.5*XMAXT*log(XMAXT)/(XMAXT + 0.5)
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESK1'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        BESK1 = 0.0
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['BESK1'], 0), (['X SO BIG K1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        if X > XMAX_[0]:
            return BESK1
        BESK1 = exp(-X)*besk1e(_X)
        return BESK1
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESK1'], 0), (['X SO SMALL K1 OVERFLOWS'], 0), ([3], 0), ([2], 0))
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESK1 = log(0.5*X)*besi1(_X) + (0.75 + csevl(([0.5*Y - 1.0], 0), (BK1CS, 0), (NTK1_, 0)))/X
    return BESK1
