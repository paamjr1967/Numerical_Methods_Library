from .._rt import _pow, cos, exp, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .r9aimp import r9aimp

FIRST_ = [True]
NAIF_ = [0]
NAIG_ = [0]
NAIP_ = [0]
X3SML_ = [0.0]
X32SML_ = [0.0]
XBIG_ = [0.0]
AIFCS = [-0.03797135849667, 0.05919188853726364, 0.0009862928057727998, 6.84884381907656e-06, 2.594202596219e-08, 
    6.176612774e-11, 1.0092454e-13, 1.2014e-16, 1e-19]
AIGCS = [0.01815236558116127, 0.02157256316601076, 0.00025678356987483, 1.42652141197e-06, 4.57211492e-09, 
    9.52517e-12, 1.392e-14, 1e-17]
AIPCS = [-0.0187519297793868, -0.0091443848250055, 0.0009010457337825, -0.0001394184127221, 2.73815815785e-05, 
    -6.2750421119e-06, 1.6064844184e-06, -4.476392158e-07, 1.334635874e-07, -4.20735334e-08, 1.3902199e-08, 
    -4.7831848e-09, 1.7047897e-09, -6.268389e-10, 2.369824e-10, -9.18641e-11, 3.64278e-11, -1.47475e-11, 
    6.0851e-12, -2.5552e-12, 1.0906e-12, -4.725e-13, 2.076e-13, -9.24e-14, 4.17e-14, -1.9e-14, 8.7e-15, 
    -4e-15, 1.9e-15, -9e-16, 4e-16, -2e-16, 1e-16, -0.0]

def aie(_X):
    """Calculate the Airy function for a negative argument and an exponentially scaled Airy function for a non-negative argument."""
    AIE = 0.0
    X = _X[0][_X[1]]
    XM_ = [0.0]
    THETA_ = [0.0]
    ETA = SQRTX = Z = 0.0
    if FIRST_[0]:
        ETA = 0.1*r1mach(([3], 0))
        NAIF_[0] = inits((AIFCS, 0), ([9], 0), ([ETA], 0))
        NAIG_[0] = inits((AIGCS, 0), ([8], 0), ([ETA], 0))
        NAIP_[0] = inits((AIPCS, 0), ([34], 0), ([ETA], 0))
        X3SML_[0] = _pow(ETA, 0.3333)
        X32SML_[0] = 1.3104*(X3SML_[0]*X3SML_[0])
        XBIG_[0] = _pow(r1mach(([2], 0)), 0.6666)
    FIRST_[0] = False
    if X >= -1.0:
        if X > 1.0:
            SQRTX = sqrt(X)
            Z = -1.0
            if X < XBIG_[0]:
                Z = 2.0/(X*SQRTX) - 1.0
            AIE = (0.28125 + csevl(([Z], 0), (AIPCS, 0), (NAIP_, 0)))/sqrt(SQRTX)
            return AIE
        Z = 0.0
        if abs(X) > X3SML_[0]:
            Z = X**3
        AIE = 0.375 + (csevl(([Z], 0), (AIFCS, 0), (NAIF_, 0)) - X*(0.25 + csevl(([Z], 0), (AIGCS, 0), (NAIG_, 0))))
        if X > X32SML_[0]:
            AIE = AIE*exp(2.0*X*sqrt(X)/3.0)
        return AIE
    r9aimp(_X, (XM_, 0), (THETA_, 0))
    AIE = XM_[0]*cos(THETA_[0])
    return AIE
