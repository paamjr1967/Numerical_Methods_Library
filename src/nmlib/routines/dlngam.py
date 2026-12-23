from .._rt import _aint, log, sin, sqrt
from .d1mach import d1mach
from .d9lgmc import d9lgmc
from .dgamma import dgamma
from .xermsg import xermsg

DXREL_ = [0.0]
PI = 3.141592653589793
SQPI2L = 0.22579135264472744
SQ2PIL = 0.9189385332046728
XMAX_ = [0.0]
FIRST_ = [True]

def dlngam(_X):
    """Compute the logarithm of the absolute value of the Gamma function."""
    DLNGAM = 0.0
    X = _X[0][_X[1]]
    SINPIY = Y = TEMP = 0.0
    if FIRST_[0]:
        TEMP = 1.0/log(d1mach(([2], 0)))
        XMAX_[0] = TEMP*d1mach(([2], 0))
        DXREL_[0] = sqrt(d1mach(([4], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 10.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DLNGAM'], 0), (['ABS(X) SO BIG DLNGAM OVERFLOWS'], 0), ([2], 0), ([2], 0))
        if X > 0.0:
            DLNGAM = SQ2PIL + (X - 0.5)*log(X) - X + d9lgmc(([Y], 0))
        if X > 0.0:
            return DLNGAM
        SINPIY = abs(sin(PI*Y))
        if SINPIY == 0.0:
            xermsg((['SLATEC'], 0), (['DLNGAM'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
        if abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
            xermsg((['SLATEC'], 0), (['DLNGAM'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
        DLNGAM = SQPI2L + (X - 0.5)*log(Y) - X - log(SINPIY) - d9lgmc(([Y], 0))
        return DLNGAM
    DLNGAM = log(abs(dgamma(_X)))
    return DLNGAM
