from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dbesi1 import dbesi1
from .dbsk1e import dbsk1e
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XMAX_ = [0.0]
XMIN_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTK1_ = [0]
BK1CS = [0.02530022733894777, -0.3531559607765449, -0.12261118082265715, -0.006975723859639864, 
    -0.0001730288957513052, -2.4334061415659684e-06, -2.213387630734726e-08, -1.4114883926335278e-10, 
    -6.666901694199329e-13, -2.427449850519366e-15, -7.023863479386288e-18, -1.6543275155100994e-20, 
    -3.233834745994449e-23, -5.331275052926527e-26, -7.513040716215723e-29, -9.155085717654187e-32]

def dbesk1(_X):
    """Compute the modified (hyperbolic) Bessel function of the third kind of order one."""
    DBESK1 = 0.0
    X = _X[0][_X[1]]
    XMAXT = Y = 0.0
    if FIRST_[0]:
        NTK1_[0] = initds((BK1CS, 0), ([16], 0), ([0.1*d1mach(([3], 0))], 0))
        XMIN_[0] = exp(max(log(d1mach(([1], 0))), -log(d1mach(([2], 0)))) + 0.01)
        XSML_[0] = sqrt(4.0*d1mach(([3], 0)))
        XMAXT = -log(d1mach(([1], 0)))
        XMAX_[0] = XMAXT - 0.5*XMAXT*log(XMAXT)/(XMAXT + 0.5)
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['DBESK1'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        DBESK1 = 0.0
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DBESK1'], 0), (['X SO BIG K1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        if X > XMAX_[0]:
            return DBESK1
        DBESK1 = exp(-X)*dbsk1e(_X)
        return DBESK1
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['DBESK1'], 0), (['X SO SMALL K1 OVERFLOWS'], 0), ([3], 0), ([2], 0))
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    DBESK1 = log(0.5*X)*dbesi1(_X) + (0.75 + dcsevl(([0.5*Y - 1.0], 0), (BK1CS, 0), (NTK1_, 0)))/X
    return DBESK1
