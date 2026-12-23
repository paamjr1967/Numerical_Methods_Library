from .._rt import _aint, log, sin, sqrt
from .gamma import gamma
from .r1mach import r1mach
from .r9lgmc import r9lgmc
from .xermsg import xermsg

FIRST_ = [True]
SQ2PIL = 0.9189385332046728
SQPI2L = 0.22579135264472744
PI = 3.141592653589793
XMAX_ = [0.0]
DXREL_ = [0.0]

def alngam(_X):
    """Compute the logarithm of the absolute value of the Gamma function."""
    ALNGAM = 0.0
    X = _X[0][_X[1]]
    Y = SINPIY = 0.0
    if FIRST_[0]:
        XMAX_[0] = r1mach(([2], 0))/log(r1mach(([2], 0)))
        DXREL_[0] = sqrt(r1mach(([4], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 10.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['ALNGAM'], 0), (['ABS(X) SO BIG ALNGAM OVERFLOWS'], 0), ([2], 0), ([2], 0))
        if X > 0.0:
            ALNGAM = SQ2PIL + (X - 0.5)*log(X) - X + r9lgmc(([Y], 0))
        if X > 0.0:
            return ALNGAM
        SINPIY = abs(sin(PI*Y))
        if SINPIY == 0.0:
            xermsg((['SLATEC'], 0), (['ALNGAM'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
        if abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
            xermsg((['SLATEC'], 0), (['ALNGAM'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR ' + 'NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
        ALNGAM = SQPI2L + (X - 0.5)*log(Y) - X - log(SINPIY) - r9lgmc(([Y], 0))
        return ALNGAM
    ALNGAM = log(abs(gamma(_X)))
    return ALNGAM
