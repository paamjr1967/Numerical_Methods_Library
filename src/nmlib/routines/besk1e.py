from .._rt import exp, log, sqrt
from .besi1 import besi1
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTK1_ = [0]
NTAK1_ = [0]
NTAK12_ = [0]
XMIN_ = [0.0]
XSML_ = [0.0]
BK1CS = [0.02530022733894777, -0.3531559607765449, -0.12261118082265715, -0.006975723859639864, 
    -0.0001730288957513052, -2.4334061415659e-06, -2.21338763073e-08, -1.411488392e-10, -6.666901e-13, 
    -2.4274e-15, -7e-18]
AK1CS = [0.2744313406973883, 0.07571989953199368, -0.0014410515564754, 6.650116955125e-05, -4.36998470952e-06, 
    3.5402774997e-07, -3.311163779e-08, 3.44597758e-09, -3.8989323e-10, 4.720819e-11, -6.04783e-12, 
    8.1284e-13, -1.1386e-13, 1.654e-14, -2.48e-15, 3.8e-16, -6e-17]
AK12CS = [0.06379308343739001, 0.02832887813049721, -0.00024753706739052, 5.7719724516e-06, -2.0689392195e-07, 
    9.73998344e-09, -5.5853361e-10, 3.732996e-11, -2.82505e-12, 2.372e-13, -2.176e-14, 2.15e-15, -2.2e-16, 
    2e-17]

def besk1e(_X):
    """Compute the exponentially scaled modified (hyperbolic) Bessel function of the third kind of order one."""
    BESK1E = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTK1_[0] = inits((BK1CS, 0), ([11], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAK1_[0] = inits((AK1CS, 0), ([17], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAK12_[0] = inits((AK12CS, 0), ([14], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = exp(max(log(r1mach(([1], 0))), -log(r1mach(([2], 0)))) + 0.01)
        XSML_[0] = sqrt(4.0*r1mach(([3], 0)))
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['BESK1E'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        if X <= 8.0:
            BESK1E = (1.25 + csevl(([(16.0/X - 5.0)/3.0], 0), (AK1CS, 0), (NTAK1_, 0)))/sqrt(X)
        if X > 8.0:
            BESK1E = (1.25 + csevl(([16.0/X - 1.0], 0), (AK12CS, 0), (NTAK12_, 0)))/sqrt(X)
        return BESK1E
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['BESK1E'], 0), (['X SO SMALL K1 OVERFLOWS'], 0), ([3], 0), ([2], 0))
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    BESK1E = exp(X)*(log(0.5*X)*besi1(_X) + (0.75 + csevl(([0.5*Y - 1.0], 0), (BK1CS, 0), (NTK1_, 0)))/X)
    return BESK1E
