from .._rt import _pow, cos, exp, log, sqrt
from .aie import aie
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .r9aimp import r9aimp
from .xermsg import xermsg

FIRST_ = [True]
NAIF_ = [0]
NAIG_ = [0]
X3SML_ = [0.0]
XMAX_ = [0.0]
AIFCS = [-0.03797135849667, 0.05919188853726364, 0.0009862928057727998, 6.84884381907656e-06, 2.594202596219e-08, 
    6.176612774e-11, 1.0092454e-13, 1.2014e-16, 1e-19]
AIGCS = [0.01815236558116127, 0.02157256316601076, 0.00025678356987483, 1.42652141197e-06, 4.57211492e-09, 
    9.52517e-12, 1.392e-14, 1e-17]

def ai(_X):
    """Evaluate the Airy function."""
    AI = 0.0
    X = _X[0][_X[1]]
    XM_ = [0.0]
    THETA_ = [0.0]
    XMAXT = Z = 0.0
    if FIRST_[0]:
        NAIF_[0] = inits((AIFCS, 0), ([9], 0), ([0.1*r1mach(([3], 0))], 0))
        NAIG_[0] = inits((AIGCS, 0), ([8], 0), ([0.1*r1mach(([3], 0))], 0))
        X3SML_[0] = _pow(r1mach(([3], 0)), 0.3334)
        XMAXT = _pow(-(1.5*log(r1mach(([1], 0)))), 0.6667)
        XMAX_[0] = XMAXT - XMAXT*log(XMAXT)/(4.0*sqrt(XMAXT) + 1.0) - 0.01
    FIRST_[0] = False
    if X >= -1.0:
        if X > 1.0:
            if X > XMAX_[0]:
                AI = 0.0
                xermsg((['SLATEC'], 0), (['AI'], 0), (['X SO BIG AI UNDERFLOWS'], 0), ([1], 0), ([1], 0))
                return AI
            AI = aie(_X)*exp(-(2.0*X*sqrt(X)/3.0))
            return AI
        Z = 0.0
        if abs(X) > X3SML_[0]:
            Z = X**3
        AI = 0.375 + (csevl(([Z], 0), (AIFCS, 0), (NAIF_, 0)) - X*(0.25 + csevl(([Z], 0), (AIGCS, 0), (NAIG_, 0))))
        return AI
    r9aimp(_X, (XM_, 0), (THETA_, 0))
    AI = XM_[0]*cos(THETA_[0])
    return AI
