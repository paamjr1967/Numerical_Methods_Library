from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dbsi1e import dbsi1e
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XMAX_ = [0.0]
XMIN_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTI1_ = [0]
BI1CS = [-0.0019717132610998596, 0.4073488766754648, 0.03483899429995946, 0.0015453945563001237, 
    4.188852109837778e-05, 7.649026764836211e-07, 1.0042493924741179e-08, 9.93220779192381e-11, 
    7.663801791844764e-13, 4.741418923816739e-15, 2.404114404074518e-17, 1.0171505007093713e-19, 
    3.6450935657866947e-22, 1.1205749502562039e-24, 2.987544193446809e-27, 6.973231093919471e-30, 
    1.43679482206208e-32]

def dbesi1(_X):
    """Compute the modified (hyperbolic) Bessel function of the first kind of order one."""
    DBESI1 = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTI1_[0] = initds((BI1CS, 0), ([17], 0), ([0.1*d1mach(([3], 0))], 0))
        XMIN_[0] = 2.0*d1mach(([1], 0))
        XSML_[0] = sqrt(4.5*d1mach(([3], 0)))
        XMAX_[0] = log(d1mach(([2], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 3.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DBESI1'], 0), (['ABS(X) SO BIG I1 OVERFLOWS'], 0), ([2], 0), ([2], 0))
        DBESI1 = exp(Y)*dbsi1e(_X)
        return DBESI1
    DBESI1 = 0.0
    if Y == 0.0:
        return DBESI1
    if Y <= XMIN_[0]:
        xermsg((['SLATEC'], 0), (['DBESI1'], 0), (['ABS(X) SO SMALL I1 UNDERFLOWS'], 0), ([1], 0), ([1], 0))
    if Y > XMIN_[0]:
        DBESI1 = 0.5*X
    if Y > XSML_[0]:
        DBESI1 = X*(0.875 + dcsevl(([Y*Y/4.5 - 1.0], 0), (BI1CS, 0), (NTI1_, 0)))
    return DBESI1
