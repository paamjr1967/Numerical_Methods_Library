from .._rt import log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTERMS_ = [0]
DXREL_ = [0.0]
SQEPS_ = [0.0]
ATNHCS = [0.0943951023931955, 0.04919843705578616, 0.002102593522455432, 0.000107355444977611, 5.978267249293e-06, 
    3.50506203088e-07, 2.1263743437e-08, 1.321694535e-09, 8.3658755e-11, 5.370503e-12, 3.48665e-13, 
    2.2845e-14, 1.508e-15, 1e-16, 6e-18]

def atanh(_X):
    """Compute the arc hyperbolic tangent."""
    ATANH = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTERMS_[0] = inits((ATNHCS, 0), ([15], 0), ([0.1*r1mach(([3], 0))], 0))
        DXREL_[0] = sqrt(r1mach(([4], 0)))
        SQEPS_[0] = sqrt(3.0*r1mach(([3], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y >= 1.0:
        xermsg((['SLATEC'], 0), (['ATANH'], 0), (['ABS(X) GE 1'], 0), ([2], 0), ([2], 0))
    if 1.0 - Y < DXREL_[0]:
        xermsg((['SLATEC'], 0), (['ATANH'], 0), (['ANSWER LT HALF PRECISION BECAUSE ABS(X) TOO NEAR 1'], 0), ([1], 0), ([1], 0))
    ATANH = X
    if Y > SQEPS_[0] and Y <= 0.5:
        ATANH = X*(1.0 + csevl(([8.0*X*X - 1.0], 0), (ATNHCS, 0), (NTERMS_, 0)))
    if Y > 0.5:
        ATANH = 0.5*log((1.0 + X)/(1.0 - X))
    return ATANH
