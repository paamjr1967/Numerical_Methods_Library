from .._rt import _aint, exp, log, sin, sqrt
from .d1mach import d1mach
from .d9lgmc import d9lgmc
from .dcsevl import dcsevl
from .dgamlm import dgamlm
from .initds import initds
from .xermsg import xermsg

DXREL_ = [0.0]
PI = 3.141592653589793
SQ2PIL = 0.9189385332046728
XMAX_ = [0.0]
XMIN_ = [0.0]
FIRST_ = [True]
NGAM_ = [0]
GAMCS = [0.00857119559098933, 0.004415381324841007, 0.05685043681599363, -0.00421983539641856, 
    0.0013268081812124603, -0.00018930245297988805, 3.606925327441245e-05, -6.056761904460864e-06, 
    1.0558295463022833e-06, -1.811967365542384e-07, 3.117724964715322e-08, -5.354219639019687e-09, 
    9.193275519859589e-10, -1.5779412802883398e-10, 2.7079806229349544e-11, -4.64681865382573e-12, 
    7.97335019200742e-13, -1.368078209830916e-13, 2.3473194865638007e-14, -4.027432614949067e-15, 
    6.910051747372101e-16, -1.185584500221993e-16, 2.034148542496374e-17, -3.490054341717406e-18, 
    5.987993856485306e-19, -1.027378057872228e-19, 1.7627028160605298e-20, -3.024320653735306e-21, 
    5.188914660218398e-22, -8.902770842456576e-23, 1.5274740684933426e-23, -2.620731256187363e-24, 
    4.496464047830539e-25, -7.714712731336878e-26, 1.323635453126044e-26, -2.2709994129429287e-27, 
    3.8964189980039913e-28, -6.685198115125953e-29, 1.1469986631400244e-29, -1.9679385863451348e-30, 
    3.376448816585338e-31, -5.793070335782136e-32]

def dgamma(_X):
    """Compute the complete Gamma function."""
    DGAMMA = 0.0
    X = _X[0][_X[1]]
    SINPIY = Y = 0.0
    N = I = 0
    if FIRST_[0]:
        NGAM_[0] = initds((GAMCS, 0), ([42], 0), ([0.1*d1mach(([3], 0))], 0))
        dgamlm((XMIN_, 0), (XMAX_, 0))
        DXREL_[0] = sqrt(d1mach(([4], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 10.0:
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['X SO BIG GAMMA OVERFLOWS'], 0), ([3], 0), ([2], 0))
        DGAMMA = 0.0
        if X < XMIN_[0]:
            xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['X SO SMALL GAMMA UNDERFLOWS'], 0), ([2], 0), ([1], 0))
        if X < XMIN_[0]:
            return DGAMMA
        DGAMMA = exp((Y - 0.5)*log(Y) - Y + SQ2PIL + d9lgmc(([Y], 0)))
        if X > 0.0:
            return DGAMMA
        if abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
            xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['ANSWER LT HALF PRECISION, X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
        SINPIY = sin(PI*Y)
        if SINPIY == 0.0:
            xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([4], 0), ([2], 0))
        DGAMMA = -(PI/(Y*SINPIY*DGAMMA))
        return DGAMMA
    N = int(X)
    if X < 0.0:
        N = N - 1
    Y = X - N
    N = N - 1
    DGAMMA = 0.9375 + dcsevl(([2.0*Y - 1.0], 0), (GAMCS, 0), (NGAM_, 0))
    if N == 0:
        return DGAMMA
    if N > 0:
        for I in range(1, N + 1):
            DGAMMA = (Y + I)*DGAMMA
        return DGAMMA
    N = -N
    if X == 0.0:
        xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['X IS 0'], 0), ([4], 0), ([2], 0))
    if X < 0.0 and X + N - 2 == 0.0:
        xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([4], 0), ([2], 0))
    if X < -0.5 and abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
        xermsg((['SLATEC'], 0), (['DGAMMA'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
    for I in range(1, N + 1):
        DGAMMA = DGAMMA/(X + I - 1)
    return DGAMMA
