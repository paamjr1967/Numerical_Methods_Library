from .._rt import log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NLNREL_ = [0]
XMIN_ = [0.0]
ALNRCS = [1.037869356274377, -0.13364301504908918, 0.019408249135520562, -0.003010755112753577, 
    0.000486946147971548, -8.1054881893175e-05, 1.3778847799559e-05, -2.380221089435e-06, 4.16404162138e-07, 
    -7.3595828378e-08, 1.3117611876e-08, -2.354670931e-09, 4.25227732e-10, -7.7190894e-11, 1.4075746e-11, 
    -2.576907e-12, 4.73424e-13, -8.7249e-14, 1.6124e-14, -2.987e-15, 5.54e-16, -1.03e-16, 1.9e-17]

def alnrel(_X):
    """Evaluate ln(1+X) accurate in the sense of relative error."""
    ALNREL = 0.0
    X = _X[0][_X[1]]
    if FIRST_[0]:
        NLNREL_[0] = inits((ALNRCS, 0), ([23], 0), ([0.1*r1mach(([3], 0))], 0))
        XMIN_[0] = -1.0 + sqrt(r1mach(([4], 0)))
    FIRST_[0] = False
    if X <= -1.0:
        xermsg((['SLATEC'], 0), (['ALNREL'], 0), (['X IS LE -1'], 0), ([2], 0), ([2], 0))
    if X < XMIN_[0]:
        xermsg((['SLATEC'], 0), (['ALNREL'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR -1'], 0), ([1], 0), ([1], 0))
    if abs(X) <= 0.375:
        ALNREL = X*(1.0 - X*csevl(([X/0.375], 0), (ALNRCS, 0), (NLNREL_, 0)))
    if abs(X) > 0.375:
        ALNREL = log(1.0 + X)
    return ALNREL
