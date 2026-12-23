from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dbesi0 import dbesi0
from .dbsk0e import dbsk0e
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XMAX_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTK0_ = [0]
BK0CS = [-0.03532739323390277, 0.3442898999246285, 0.0359799365153615, 0.001264615411446926, 
    2.286212103119452e-05, 2.5347910790261494e-07, 1.904516377220209e-09, 1.0349695257633625e-11, 
    4.2598161427910826e-14, 1.3744654358807508e-16, 3.5708965285083736e-19, 7.631643660116437e-22, 
    1.365424988440782e-24, 2.075275266906668e-27, 2.7128142180729857e-30, 3.0825938879146666e-33]

def dbesk0(_X):
    """Compute the modified (hyperbolic) Bessel function of the third kind of order zero."""
    DBESK0 = 0.0
    X = _X[0][_X[1]]
    XMAXT = Y = 0.0
    if FIRST_[0]:
        NTK0_[0] = initds((BK0CS, 0), ([16], 0), ([0.1*d1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.0*d1mach(([3], 0)))
        XMAXT = -log(d1mach(([1], 0)))
        XMAX_[0] = XMAXT - 0.5*XMAXT*log(XMAXT)/(XMAXT + 0.5)
    FIRST_[0] = False
    if X <= 0.0:
        xermsg((['SLATEC'], 0), (['DBESK0'], 0), (['X IS ZERO OR NEGATIVE'], 0), ([2], 0), ([2], 0))
    if X > 2.0:
        DBESK0 = 0.0
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DBESK0'], 0), (['X SO BIG K0 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        if X > XMAX_[0]:
            return DBESK0
        DBESK0 = exp(-X)*dbsk0e(_X)
        return DBESK0
    Y = 0.0
    if X > XSML_[0]:
        Y = X*X
    DBESK0 = -(log(0.5*X)*dbesi0(_X)) - 0.25 + dcsevl(([0.5*Y - 1.0], 0), (BK0CS, 0), (NTK0_, 0))
    return DBESK0
