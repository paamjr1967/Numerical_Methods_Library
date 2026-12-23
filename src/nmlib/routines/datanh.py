from .._rt import log, sqrt
from .d1mach import d1mach
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

DXREL_ = [0.0]
SQEPS_ = [0.0]
FIRST_ = [True]
NTERMS_ = [0]
ATNHCS = [0.0943951023931955, 0.04919843705578616, 0.002102593522455433, 0.00010735544497761166, 
    5.978267249293031e-06, 3.505062030889135e-07, 2.1263743437653402e-08, 1.3216945357155272e-09, 
    8.36587550117807e-11, 5.370503749311002e-12, 3.4866594701571077e-13, 2.284549509603433e-14, 
    1.508407105944793e-15, 1.0024188168041091e-16, 6.69867473816507e-18, 4.497954546494931e-19, 
    3.0329544742794535e-20, 2.0527020641909367e-21, 1.3938489770538376e-22, 9.492580637224577e-24, 
    6.481915448242307e-25, 4.4367302057236154e-26, 3.0434656185431618e-27, 2.0918812987923934e-28, 
    1.4404454112340507e-29, 9.93537468314164e-31, 6.86346244435826e-32]

def datanh(_X):
    """Compute the arc hyperbolic tangent."""
    DATANH = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTERMS_[0] = initds((ATNHCS, 0), ([27], 0), ([0.1*d1mach(([3], 0))], 0))
        DXREL_[0] = sqrt(d1mach(([4], 0)))
        SQEPS_[0] = sqrt(3.0*d1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y >= 1.0:
        xermsg((['SLATEC'], 0), (['DATANH'], 0), (['ABS(X) GE 1'], 0), ([2], 0), ([2], 0))
    if 1.0 - Y < DXREL_[0]:
        xermsg((['SLATEC'], 0), (['DATANH'], 0), (['ANSWER LT HALF PRECISION BECAUSE ABS(X) TOO NEAR 1'], 0), ([1], 0), ([1], 0))
    DATANH = X
    if Y > SQEPS_[0] and Y <= 0.5:
        DATANH = X*(1.0 + dcsevl(([8.0*X*X - 1.0], 0), (ATNHCS, 0), (NTERMS_, 0)))
    if Y > 0.5:
        DATANH = 0.5*log((1.0 + X)/(1.0 - X))
    return DATANH
