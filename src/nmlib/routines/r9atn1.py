from .._rt import atan, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
NTATN1_ = [0]
XSML_ = [0.0]
XBIG_ = [0.0]
XMAX_ = [0.0]
ATN1CS = [-0.03283997535355202, 0.05833432343172412, -0.00740036969671964, 0.00100978419933728, 
    -0.00014397871635652, 2.114512648992e-05, -3.17232107425e-06, 4.8366203654e-07, -7.467746546e-08, 
    1.164800896e-08, -1.83208837e-09, 2.9019082e-10, -4.623885e-11, 7.40552e-12, -1.19135e-12, 1.924e-13, 
    -3.118e-14, 5.06e-15, -8.2e-16, 1.3e-16, -2e-17]

def r9atn1(_X):
    """Evaluate ATAN(X) from first order relative accuracy so that ATAN(X) = X + X**3*R9ATN1(X)."""
    R9ATN1 = 0.0
    X = _X[0][_X[1]]
    EPS = Y = 0.0
    if FIRST_[0]:
        EPS = r1mach(([3], 0))
        NTATN1_[0] = inits((ATN1CS, 0), ([21], 0), ([0.1*EPS], 0))
        XSML_[0] = sqrt(0.1*EPS)
        XBIG_[0] = 1.571/sqrt(EPS)
        XMAX_[0] = 1.571/EPS
    FIRST_[0] = False
    Y = abs(X)
    if Y > 1.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['R9ATN1'], 0), (['NO PRECISION IN ANSWER BECAUSE X IS TOO BIG'], 0), ([2], 0), ([2], 0))
        if Y > XBIG_[0]:
            xermsg((['SLATEC'], 0), (['R9ATN1'], 0), (['ANSWER LT HALF PRECISION BECAUSE X IS TOO BIG'], 0), ([1], 0), ([1], 0))
        R9ATN1 = (atan(X) - X)/X**3
        return R9ATN1
    if Y <= XSML_[0]:
        R9ATN1 = -0.3333333333333333
    if Y <= XSML_[0]:
        return R9ATN1
    R9ATN1 = -0.25 + csevl(([2.0*Y*Y - 1.0], 0), (ATN1CS, 0), (NTATN1_, 0))
    return R9ATN1
