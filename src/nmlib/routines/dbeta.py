from .._rt import exp, log
from .d1mach import d1mach
from .dgamlm import dgamlm
from .dgamma import dgamma
from .dlbeta import dlbeta
from .xermsg import xermsg

ALNSML_ = [0.0]
XMAX_ = [0.0]
FIRST_ = [True]

def dbeta(_A, _B):
    """Compute the complete Beta function."""
    DBETA = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    XMIN_ = [0.0]
    if FIRST_[0]:
        dgamlm((XMIN_, 0), (XMAX_, 0))
        ALNSML_[0] = log(d1mach(([1], 0)))
    FIRST_[0] = False
    if A <= 0.0 or B <= 0.0:
        xermsg((['SLATEC'], 0), (['DBETA'], 0), (['BOTH ARGUMENTS MUST BE GT 0'], 0), ([2], 0), ([2], 0))
    if A + B < XMAX_[0]:
        DBETA = dgamma(_A)*dgamma(_B)/dgamma(([A + B], 0))
    if A + B < XMAX_[0]:
        return DBETA
    DBETA = dlbeta(_A, _B)
    if DBETA < ALNSML_[0]:
        DBETA = 0.0
        xermsg((['SLATEC'], 0), (['DBETA'], 0), (['A AND/OR B SO BIG BETA UNDERFLOWS'], 0), ([1], 0), ([1], 0))
        return DBETA
    DBETA = exp(DBETA)
    return DBETA
