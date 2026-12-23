from .._rt import _aint, exp, log, sin, sqrt
from .csevl import csevl
from .gamlim import gamlim
from .inits import inits
from .r1mach import r1mach
from .r9lgmc import r9lgmc
from .xermsg import xermsg

FIRST_ = [True]
PI = 3.141592653589793
SQ2PIL = 0.9189385332046728
NGCS_ = [0]
XMIN_ = [0.0]
XMAX_ = [0.0]
DXREL_ = [0.0]
GCS = [0.00857119559098933, 0.004415381324841007, 0.05685043681599363, -0.004219835396418561, 
    0.00132680818121246, -0.000189302452979888, 3.60692532744124e-05, -6.0567619044608e-06, 
    1.0558295463022e-06, -1.811967365542e-07, 3.11772496471e-08, -5.354219639e-09, 9.193275519e-10, 
    -1.57794128e-10, 2.70798062e-11, -4.6468186e-12, 7.97335e-13, -1.368078e-13, 2.34731e-14, -4.0274e-15, 
    6.91e-16, -1.185e-16, 2.03e-17]

def gamma(_X):
    """Compute the complete Gamma function."""
    GAMMA = 0.0
    X = _X[0][_X[1]]
    Y = SINPIY = 0.0
    N = I = 0
    if FIRST_[0]:
        NGCS_[0] = inits((GCS, 0), ([23], 0), ([0.1*r1mach(([3], 0))], 0))
        gamlim((XMIN_, 0), (XMAX_, 0))
        DXREL_[0] = sqrt(r1mach(([4], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 10.0:
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['X SO BIG GAMMA OVERFLOWS'], 0), ([3], 0), ([2], 0))
        GAMMA = 0.0
        if X < XMIN_[0]:
            xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['X SO SMALL GAMMA UNDERFLOWS'], 0), ([2], 0), ([1], 0))
        if X < XMIN_[0]:
            return GAMMA
        GAMMA = exp((Y - 0.5)*log(Y) - Y + SQ2PIL + r9lgmc(([Y], 0)))
        if X > 0.0:
            return GAMMA
        if abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
            xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['ANSWER LT HALF PRECISION, X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
        SINPIY = sin(PI*Y)
        if SINPIY == 0.0:
            xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([4], 0), ([2], 0))
        GAMMA = -(PI/(Y*SINPIY*GAMMA))
        return GAMMA
    N = int(X)
    if X < 0.0:
        N = N - 1
    Y = X - N
    N = N - 1
    GAMMA = 0.9375 + csevl(([2.0*Y - 1.0], 0), (GCS, 0), (NGCS_, 0))
    if N == 0:
        return GAMMA
    if N > 0:
        for I in range(1, N + 1):
            GAMMA = (Y + I)*GAMMA
        return GAMMA
    N = -N
    if X == 0.0:
        xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['X IS 0'], 0), ([4], 0), ([2], 0))
    if X < 0.0 and X + N - 2 == 0.0:
        xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([4], 0), ([2], 0))
    if X < -0.5 and abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
        xermsg((['SLATEC'], 0), (['GAMMA'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
    for I in range(1, N + 1):
        GAMMA = GAMMA/(X + I - 1)
    return GAMMA
